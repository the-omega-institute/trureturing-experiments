# What a fine tile can tell a coarse tile through eight bits

A coarse grid of $4\times4\times4$ cells is flooded step by step. One corner block of eight cells is refined: a second grid of $4\times4\times4$ finer cells, with obstacles of its own, stands in for it. In every round the coarse grid hands eight bits to the fine grid, the fine grid floods for $r$ rounds, and it returns eight bits. This note determines what comes out. The number $r$ changes only the speed. The final coarse picture is the same for every $r$, also for $r=0$, and it depends on the fine obstacles only through one bit for each of the eight blocks: is the block completely filled? So the coarse grid may report cells as reached that no fine path reaches. We give the exact condition under which the report is always true, list the smallest obstacles for which it is false (24 sets of four cells), and show which of these errors can be repaired by a better rule for the eight bits and which cannot.

## 1. The question

[Section 38.43.2](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s43-chairtile64-parallel-field-execution-vs-turing-tape-pseudo-time.md#sec-ch38-43-2) of *Geometric Intuition for Quantum Computing* stores the 64 cells of a $4\times4\times4$ tile in one 64-bit word and floods the tile with six guarded shifts. It then couples two such words. The *mother* tile has a window, the block $[2,4)^3$ of eight cells. When a window cell is lit, the mother calls a *child* tile that refines the window. Each of the eight window bits is spread over one octant of the child, the child floods for a budget of $r$ rounds around its own obstacles, and each octant that contains a lit cell sends one bit back. The section also states, from an exhaustive search, how many child rounds are needed until the child word no longer changes: 32 are always enough and 31 are not. [Section 38.48](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s48-fractal-isomorphic-hierarchy-and-1to2-spatiotemporal-renormalization.md#sec-ch38-48-2) uses the same exchange in a tower of levels.

Four questions remain.

1. Does the final word of the mother depend on the budget?
2. When does it agree with the *truth*, that is, with the cells that can really be reached if the window is replaced by the fine child cells?
3. How small can an obstacle be for which it does not agree?
4. Is an error the fault of the rule for the returned byte, or of the eight-bit window itself?

The answers are: no (Theorem 1); exactly under two conditions (A) and (B) on the paths inside the child (Theorem 3); four cells, and there are 24 such sets (Theorem 4); some errors are the fault of the rule and others of the window (Theorems 5 and 6).

A small case shows what goes wrong. Let the child obstacle fill octant 7, the block at the far corner, except for the last cell $(3,3,3)$. This cell is open, but its three neighbours are walls. No path leads to it. The octant is not completely filled, so the mother treats it as open and reports it as reached.

## 2. Definitions

**Tile and words.** A cell is a point $(x,y,z)$ with coordinates in $\lbrace0,1,2,3\rbrace$. It has the index $x+4y+16z$. Two cells are *adjacent* if they differ by 1 in exactly one coordinate. A 64-bit word is a set of cells: bit $i$ is 1 if cell $i$ belongs to the set. Let $\mathbb T$ be the set of all 64 cells. The unit vectors are $e_x,e_y,e_z$.

**Step.** For a wall $X\subseteq\mathbb T$ and a set $w\subseteq\mathbb T$ let

$$
F_X(w)=\lbrace c\in\mathbb T\setminus X:\ c\in w\text{ or a cell adjacent to }c\text{ is in }w\rbrace .
$$

This is equation (38.43.3) of the book. That the six guarded shifts compute this set for all words $X$ and $w$ is checked in Lean ([`read_step`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/ChairTile64Step.lean#L72)). $F_X$ is monotone in $w$, and $F_X(w)\supseteq w$ if $w\cap X=\emptyset$. We write $F_X^t$ for $t$ steps in succession.

**Octants.** Let $Q=\lbrace0,1\rbrace^3$ be the vertices of the cube. We number $k=(k_x,k_y,k_z)$ as $k_x+2k_y+4k_z\in\lbrace0,\dots,7\rbrace$. Two elements of $Q$ are adjacent if they differ in one coordinate. A byte is a set of octants. For $S\subseteq Q$ let $\mathrm{cl}(S)$ be $S$ together with all neighbours of its elements in $Q$.

**Mother.** The *window* is $\lbrace\omega(k):k\in Q\rbrace$ with $\omega(k)=(2,2,2)+k$, the mask `0xCC00CC0000000000`. The other 56 cells are the *body*. For a byte $b$ put $\omega(b)=\lbrace\omega(k):k\in b\rbrace$, and for a set $w$ of cells let $\mathrm{byte}(w)=\lbrace k:\omega(k)\in w\rbrace$. A *mother wall* $M$ is a set of body cells. So the window cells are never walls for the mother; what blocks them is described by the child.

**Child.** The child tile is a second copy of $\mathbb T$. Its octant $k$ is $\mathrm{Oct}(k)=2k+\lbrace0,1\rbrace^3$. A *child wall* $X$ is any set of child cells, and the other child cells are *open*. For a byte $b$ and a set $c$ of child cells let

$$
\mathrm{inflate}(b)=\bigcup_{k\in b}\mathrm{Oct}(k),\qquad \mathrm{reduce}(c)=\lbrace k: c\cap\mathrm{Oct}(k)\ne\emptyset\rbrace .
$$

An octant is *blocked* if all its eight cells are walls. Let $B=B(X)$ be the set of blocked octants. In Section 38.48 it is called $\mathsf{Coarsen}_\forall(X)$. For $k\notin B$ let $C(k)$ be the connected component of $k$ in the graph $Q$ with $B$ removed. The *solid part* of $X$ is $\mathrm{inflate}(B)\subseteq X$.

**One round.** Let $r\ge0$ be the *budget*. For $w\subseteq\mathbb T$ let $u=F_M(w)$ and

$$
c_0=\mathrm{inflate}(\mathrm{byte}(u))\setminus X,\qquad c_{j+1}=F_X(c_j),\qquad
G_r(w)=(u\cap\text{body})\cup\omega(\mathrm{reduce}(c_r)).
$$

This is the round of Section 38.43.2. The book calls the child only if $\mathrm{byte}(u)$ is not empty. If it is empty, all $c_j$ are empty and the formula returns $u$, so it covers this case too. The book also removes the mother wall from the returned bits, which has no effect because $M$ contains no window cell.

The *two-scale machine* starts with a set $w_0=s$ of open body cells, the *seed*, and iterates $w_{t+1}=G_r(w_t)$ until nothing changes.

**Truth.** The *fine grid* consists of the $8\times8\times8$ cells $p$ with coordinates in $\lbrace0,\dots,7\rbrace$. Every mother cell $v$ is the block of the eight fine cells $p$ with $\lfloor p/2\rfloor=v$. The fine cells in $[4,8)^3$, which make up the blocks of the window, are the child cells: $p$ is the child cell $p-(4,4,4)$. So the block of $\omega(k)$ is $\mathrm{Oct}(k)$. A fine cell in a body block is open if the block is not in $M$. A fine cell in $[4,8)^3$ is open if the child cell is not in $X$. For a seed $s$ of open body cells let $\mathrm{Truth}_X(M,s)$ be the set of mother cells whose block contains an open fine cell that can be reached from a block of $s$ through adjacent open fine cells.

**Ports.** A *port* is a pair $f=(k,d)$ of an octant $k$ and a direction $d\in\lbrace x,y,z\rbrace$ with $k_d=0$. There are 12 ports. They belong to the octants $0,\dots,6$. We write $k_f=k$ and $d_f=d$. The *face* $\Phi_f$ consists of the four cells of $\mathrm{Oct}(k)$ whose coordinate $d$ is 0. The *port cell* is the body cell $b_f=\omega(k)-e_d$. Two different ports are *neighbours* if their port cells are adjacent, and *apart* otherwise.

**Signature.** For a child wall $X$ and a port $f$ let $E_f$ be the union of all connected components of open child cells that contain a cell of $\Phi_f$, and let $O(f)=\mathrm{reduce}(E_f)$. For ports $f,g$ let $J(f,g)$ be the statement $E_f\cap\Phi_g\ne\emptyset$, that is, an open child path joins the two faces. $J$ is symmetric. The *signature* of $X$ consists of the twelve sets $O(f)$ and the truth values $J(f,g)$ for the pairs of ports that are apart. We write $O_X$, $J_X$ where the wall is not clear.

**Lemma 1.** (a) $\omega(k)$ and $\omega(k')$ are adjacent if and only if $k$ and $k'$ are adjacent in $Q$. (b) The adjacent pairs of a body cell and a window cell are exactly the 12 pairs $(b_f,\omega(k_f))$. The 12 port cells are different. (c) Two ports are neighbours if and only if they have the same direction and adjacent octants. So 12 of the 66 pairs are neighbours and 54 are apart.

*Proof.* (a) is clear from $\omega(k)=(2,2,2)+k$. (b) Let the body cell $v$ be adjacent to $\omega(k)$. If $v=\omega(k)+e_d$, then $v$ has all coordinates at least 2 and is a window cell. So $v=\omega(k)-e_d$, and this is a body cell only if $k_d=0$. Then $v$ has coordinate 1 in direction $d$ and coordinates 2 or 3 otherwise. So $v$ determines $d$, and then $k$. (c) If $d_f\ne d_g$, then $b_f$ and $b_g$ differ in the coordinates $d_f$ and $d_g$, since one of the values is 1 and the other at least 2. If $d_f=d_g$, they differ exactly where $k_f$ and $k_g$ differ. For each direction the four ports form a $2\times2$ square with 4 adjacent pairs. ∎

## 3. Results

**Theorem 1 (the budget does not matter).** Let $M$ be a mother wall, $X$ a child wall with the set $B$ of blocked octants, and $W=M\cup\omega(B)$. Let $s\subseteq\mathbb T\setminus W$, for example any set of open body cells, and let $R$ be the set of all cells that are joined to $s$ by a path of adjacent cells outside $W$. For a budget $r\ge0$ let $w_0=s$ and $w_{t+1}=G_r(w_t)$.

1. For all $t$, $w_t\subseteq w_{t+1}$ and $F_W^t(s)\subseteq w_t\subseteq R$. There is a first $t=T(r)$ with $w_{t+1}=w_t$, and $w_t=R$ for all $t\ge T(r)$.
2. For $r=0$ the run is the flood of a single tile with the wall $W$: $w_t=F_W^t(s)$ for all $t$.
3. A larger budget never makes the run longer: $T(r')\le T(r)$ for $r\le r'$. For $r\ge63$ all maps $G_r$ are equal.

So the final word is $R$ for every budget, and it depends on the child wall only through the byte $B$. This byte can be read off the wall without a single child step.

**Theorem 2 (what the truth depends on).** For two child walls $X$ and $Y$, $\mathrm{Truth}_X(M,s)=\mathrm{Truth}_Y(M,s)$ holds for all mother walls $M$ and all seeds $s$ if and only if $X$ and $Y$ have the same signature. Seeds of one cell are enough for the "only if" part.

**Theorem 3 (when the machine is right).** Let $X$ be a child wall and $r\ge0$. A port $f$ is *live* if $k_f\notin B$.

1. For all $M$ and $s$ the final word of the machine is $\mathrm{Truth}_Y(M,s)$, where $Y=\mathrm{inflate}(B)$ is the solid part of $X$.
2. It always contains $\mathrm{Truth}_X(M,s)$.
3. It equals $\mathrm{Truth}_X(M,s)$ for all $M$ and $s$ if and only if both of the following hold.
   - **(A)** For every live port $f$, $O(f)=C(k_f)$. That is, the paths that enter through $\Phi_f$ reach every octant that can be reached in the cube graph without the blocked octants.
   - **(B)** For any two live ports $f,g$ that are apart, with $C(k_f)=C(k_g)$, $J(f,g)$ holds.

(A) alone is not enough. Sections 9.3 and 9.4 give walls that satisfy (A) and violate (B).

**Theorem 4 (the smallest false reports).** If $X$ has at most three cells, the machine is right for all $M$ and $s$. Among the $\binom{64}4=635376$ walls with four cells there are exactly 24 for which it is wrong for some $M$ and $s$. For each port $f=(k,d)$ these are

- the face $\Phi_f$ itself, and
- the set $N\cup\lbrace q\rbrace$, where $N$ consists of the three neighbours of the cube corner $3k\in\Phi_f$ and $q$ is the cell of $\Phi_f$ diagonally opposite to this corner. Then the corner is the only open cell of $\Phi_f$, and it has no open neighbour.

All 24 walls violate (A).

**Better rules for the byte.** Suppose we keep the eight-bit window and the step of the mother, but let the child compute the returned byte in any way it likes, with memory. The child knows its wall $X$. It does not know $M$ or $s$. A *window rule* for $X$ is a sequence of maps $\Psi_0,\Psi_1,\dots$, where $\Psi_t$ takes $t+1$ bytes and returns a byte. Its run is

$$
w_0=s,\qquad u_t=F_M(w_t),\qquad \beta_t=\mathrm{byte}(u_t),\qquad w_{t+1}=(u_t\cap\text{body})\cup\omega\bigl(\Psi_t(\beta_0,\dots,\beta_t)\bigr).
$$

The rule reads the window of the stepped word $u_t$, as the machine does. It is *exact* if for every mother wall $M$ and every seed $s$ the run is constant from some round on and equal to $\mathrm{Truth}_X(M,s)$ there. The machine of the book is the window rule $\Psi_t=\mathrm{reduce}(F_X^r(\mathrm{inflate}(\beta_t)\setminus X))$.

**Theorem 5 (what the window allows).** An exact window rule for $X$ exists if and only if both of the following hold.

- **(N1)** $O(f)=O(f')$ whenever $k_f=k_{f'}$.
- **(N2)** For any two ports $f,g$ that are apart, $k_g\in O(f)$ implies $J(f,g)$.

If (A) holds and (B) fails, then (N2) fails. (N2) also fails for the 24 walls of Theorem 4. So for all these walls no window rule is exact.

If (N1) holds, we write $O(k)$ for the common value of $O(f)$ over the ports $f$ with $k_f=k$, and for a set $P\subseteq\lbrace0,\dots,6\rbrace$ we put $\Omega(P)=\bigcup_{k\in P}O(k)$.

**Theorem 6 (rules without memory).** An exact window rule in which $\Psi_t$ depends only on $t$ and on the present byte $\beta_t$ exists if and only if (N1), (N2) and the following condition hold.

- **(N3)** For $P,P'\subseteq\lbrace0,\dots,6\rbrace$, $P\cup\mathrm{cl}(\Omega(P))=P'\cup\mathrm{cl}(\Omega(P'))$ implies $\Omega(P)=\Omega(P')$.

Section 9.6 gives a wall that satisfies (N1) and (N2) and violates (N3). There the child needs memory. Section 9.7 gives a wall that satisfies all three conditions, but for which no rule that sees $\beta_t$ alone, without the round number $t$, is exact.

**What Lean checks.** The description of the step in Section 2 is the theorem `read_step` of the Lean library trureturing, linked there. That $\mathrm{byte}(\omega(b))=b$ for every byte is [`pext_pdep`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/ChairTile64Window.lean#L66). The wall-free relation between coarse and fine rounds used in Section 38.48 is [`coarsen_reached_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/Polycubes/OctantDilation.lean#L175); it is not used here. All other statements of this note rest on the written proofs below.

## 4. The budget: proof of Theorem 1

**Lemma 2 (paths in the child).** (a) $\mathrm{reduce}(\mathrm{inflate}(b)\setminus X)=b\setminus B$ for every byte $b$. (b) The octants visited by a path of open child cells are not blocked, and two consecutive cells lie in the same octant or in octants adjacent in $Q$. So all these octants lie in one component $C(k)$. (c) If $c_0\cap X=\emptyset$ and $c_{j+1}=F_X(c_j)$, then $c_0\subseteq c_1\subseteq\cdots$, every cell of $c_j$ is joined to a cell of $c_0$ by a path of open cells, and $c_j=c_{63}$ for $j\ge63$.

*Proof.* (a) An octant contains an open cell if and only if it is not blocked. (b) A visited octant contains an open cell. A step changes one coordinate by 1. So at most one coordinate of the octant changes, and by 1. (c) The first two claims follow by induction. If $c_0$ is empty, so are all $c_j$. Otherwise the sizes lie between 1 and 64, so there are at most 63 strict inclusions. After the first equality the sequence is constant. ∎

For $w\subseteq\mathbb T\setminus W$ let $\mathrm{Reach}(w)$ be the set of cells joined to $w$ by paths outside $W$.

**Lemma 3 (one round).** For $w\subseteq\mathbb T\setminus W$ and $r\ge0$: $F_W(w)\subseteq G_r(w)\subseteq\mathrm{Reach}(w)$, $G_r(w)\cap W=\emptyset$, and $G_0(w)=F_W(w)$.

*Proof.* Let $u=F_M(w)$ and $\beta=\mathrm{byte}(u)$. The walls $M$ and $W$ have the same body cells. So $u$ and $F_W(w)$ have the same body part. On the window $W$ has the additional walls $\omega(B)$, so $\mathrm{byte}(F_W(w))=\beta\setminus B$. By Lemma 2(a) this is $\mathrm{reduce}(c_0)$. This proves $G_0(w)=F_W(w)$. Since $c_0\subseteq c_r$, it also proves $F_W(w)\subseteq G_r(w)$.

The body part of $G_r(w)$ avoids $M$. Its window part avoids $\omega(B)$, because $c_r$ contains no wall. So $G_r(w)\cap W=\emptyset$.

The body part of $G_r(w)$ lies in $F_W(w)\subseteq\mathrm{Reach}(w)$. Let $\omega(k)$ be a cell of the window part. By Lemma 2(c) some cell of $c_r\cap\mathrm{Oct}(k)$ is joined to a cell of $c_0$, in an octant $k'\in\beta$, by a path of open child cells. By Lemma 2(b) the octants along this path form a walk from $k'$ to $k$ in $Q$ without $B$, up to repetitions. By Lemma 1(a) their images under $\omega$ form a walk outside $W$. It starts in $\omega(k')\in F_W(w)$, because $k'\in\beta\setminus B$. So $\omega(k)\in\mathrm{Reach}(w)$. ∎

*Proof of Theorem 1.* (1) By Lemma 3 and induction, $w_t\cap W=\emptyset$ for all $t$. Hence $w_t\subseteq F_W(w_t)\subseteq G_r(w_t)=w_{t+1}$. If $F_W^t(s)\subseteq w_t\subseteq R$, then $F_W^{t+1}(s)\subseteq F_W(w_t)\subseteq w_{t+1}\subseteq\mathrm{Reach}(w_t)\subseteq R$. An increasing sequence of subsets of $\mathbb T$ must repeat. If $w_{t+1}=w_t$, then $F_W(w_t)\subseteq w_t$. So $w_t$ contains $s$ and is closed under adjacency outside $W$, which means $w_t\supseteq R$. Hence $w_t=R$, and the sequence stays there.

(2) This is $G_0=F_W$ on sets outside $W$.

(3) $G_r(w)$ is composed of monotone maps of $w$. By Lemma 2(c) it can only grow with $r$, and it does not change for $r\ge63$. Mark the runs by their budgets. By induction $w^{(r)}_t\subseteq w^{(r')}_t$ for $r\le r'$. At $t=T(r)$ this gives $R\subseteq w_t^{(r')}\subseteq R$. By (1) the run with budget $r'$ then stays at $R$, so $T(r')\le t$. ∎

## 5. From the fine grid to twelve ports: proof of Theorem 2

**Lemma 4 (only port cells touch the child).** Let $\Gamma$ be the graph whose vertices are the open body cells and the open child cells, with three kinds of edges: adjacent open body cells, adjacent open child cells, and $b_f$ with every open cell of $\Phi_f$ for each port $f$ with $b_f\notin M$. Then $\mathrm{Truth}_X(M,s)$ consists of the body cells that are joined to $s$ in $\Gamma$ and of the cells $\omega(k)$ for which some open cell of $\mathrm{Oct}(k)$ is joined to $s$ in $\Gamma$.

*Proof.* Map an open fine cell $p$ to its block $\lfloor p/2\rfloor$ if this is a body cell, and to the child cell $p-(4,4,4)$ otherwise. We show that adjacent open fine cells $p,p'$ have equal or adjacent images in $\Gamma$. This is clear if both belong to the body or both to the child. Let $p$ belong to the body and $p'\in[4,8)^3$ to the child. If $p=p'+e_d$, then $p$ would also lie in $[4,8)^3$. So $p=p'-e_d$ with $p'_d=4$. The child cell $p'-(4,4,4)$ has coordinate 0 in direction $d$. Let $k$ be its octant. Then $k_d=0$, the cell lies on $\Phi_f$ for the port $f=(k,d)$, and $\lfloor p/2\rfloor=\omega(k)-e_d=b_f$.

Conversely, the eight fine cells of an open body block are connected, two adjacent open body blocks contain adjacent fine cells, and an open cell of $\Phi_f$ is adjacent to a fine cell of the block $b_f$ by the same computation. So a path in $\Gamma$ lifts to a path of open fine cells. ∎

**Lemma 5 (the truth from the signature).** Let $\Delta$ be the graph on the open body cells in which adjacent cells are joined, and $b_f$ is joined to $b_g$ whenever the ports $f,g$ are apart and $J(f,g)$ holds. Let $R_B$ be the set of body cells that are joined to $s$ in $\Delta$. Then

$$
\mathrm{Truth}_X(M,s)=R_B\cup\omega\Bigl(\bigcup_{b_f\in R_B}O(f)\Bigr).
$$

*Proof.* Take a path in $\Gamma$ between two body cells and cut it at its body cells. Two consecutive body cells are adjacent, or the path runs between them through child cells only. In the second case it leaves a port cell $b_f$ through $\Phi_f$, stays in one component of the open child cells and arrives at a port cell $b_g$ through $\Phi_g$. So $f=g$ or $J(f,g)$ holds. If $f$ and $g$ are neighbours, $b_f$ and $b_g$ are adjacent anyway. So the two cells are equal or joined in $\Delta$. Conversely, $J(f,g)$ gives a path from $b_f$ to $b_g$ in $\Gamma$. Hence $R_B$ is the set of body cells joined to $s$ in $\Gamma$.

Let an open child cell $c$ be joined to $s$ in $\Gamma$ and let $b_f$ be the last body cell on the path. The rest of the path enters through $\Phi_f$ and stays in one component, so $c\in E_f$. Conversely, if $b_f\in R_B$, then all of $E_f$ is joined to $s$, because each of its components has a cell on $\Phi_f$. So the child cells joined to $s$ are the union of the sets $E_f$ with $b_f\in R_B$. Lemma 4 finishes the proof. ∎

*Proof of Theorem 2.* If the signatures agree, so do the truths, by Lemma 5. Conversely, let only the port cell $b_f$ be open in the body, and let it be the seed. Then the truth is $\lbrace b_f\rbrace\cup\omega(O(f))$. So the truths determine all sets $O(f)$. For ports $f,g$ that are apart, let only $b_f$ and $b_g$ be open and let $b_f$ be the seed. The two cells are not adjacent, so $b_g$ belongs to the truth if and only if $J(f,g)$ holds. ∎

## 6. When the machine is right: proof of Theorem 3

(1) For the wall $Y=\mathrm{inflate}(B)$ each of the 64 blocks of the fine grid is entirely open or entirely closed. The closed ones are the blocks of $W=M\cup\omega(B)$. An open block is connected, and two blocks contain adjacent fine cells if and only if they are adjacent. So $\mathrm{Truth}_Y(M,s)$ is the set of cells joined to $s$ outside $W$. This is $R$, the final word by Theorem 1.

(2) $Y\subseteq X$, so every path that is open for $X$ is open for $Y$.

(3) By (1) and Theorem 2 the machine is right for all $M$ and $s$ if and only if $X$ and $Y$ have the same signature. The components of open cells for $Y$ are the sets $\mathrm{inflate}(C)$ for the components $C$ of $Q$ without $B$. So $O_Y(f)=C(k_f)$ for live $f$, and $J_Y(f,g)$ holds if and only if $f$ and $g$ are live with $C(k_f)=C(k_g)$. If $f$ is not live, then $\Phi_f$ consists of walls of $X$ and of $Y$. So $O_X(f)=O_Y(f)=\emptyset$, and $J_X(f,g)$, $J_Y(f,g)$ are false for all $g$. For live $f$, Lemma 2(b) gives $O_X(f)\subseteq C(k_f)$, and it shows that $J_X(f,g)$ implies that $g$ is live with $C(k_f)=C(k_g)$. So the sets $O$ agree if and only if (A) holds, and the values of $J$ on the pairs that are apart agree if and only if (B) holds. ∎

The proof of Theorem 2 turns every failure into a counterexample for the machine. If (A) fails at $f$, open only $b_f$ in the body. The machine reports window cells that are not reached. If (B) fails at $f,g$, open only $b_f$ and $b_g$ and seed $b_f$. The machine walks through the window and lights $b_g$, and the fine paths do not get there.

## 7. Obstacles of at most four cells: proof of Theorem 4

A *line* is a set of four cells that differ in one coordinate only. There are 16 lines in each of the three directions. A line is *clean* if it contains no wall.

**Lemma 6.** Let $X$ be a set of at most four cells.

1. All clean lines lie in one component $H$ of the open cells.
2. At most one open cell $c$ lies outside $H$. If there is one, all its neighbours are walls, and either $c$ is a corner of the tile with three neighbours, or $c$ lies on an edge of the tile, has four neighbours, and $X$ is the set of these.

*Proof.* (1) Consider the four layers $z=0,1,2,3$, and let $a_z$ be the number of walls in layer $z$.

Suppose first that one layer contains four walls. The other layers have no wall. Each of the at least 12 clean lines in direction $z$ meets them all. So these three layers and all clean lines in direction $z$ lie in one component. Let a clean line in direction $x$ or $y$ lie in the layer with the walls. The line in direction $z$ through one of its cells contains no wall, because all walls are in this layer and the cell is open. So it is clean, and the first line belongs to the same component.

Now let $a_z\le3$ for all $z$. In layer $z$ at most $a_z$ of the four lines in direction $x$ contain a wall, and the same holds for direction $y$. So there are clean lines in both directions. Each clean line in direction $x$ crosses each clean line in direction $y$ of the same layer, so all of them lie in one component. The cells of the layer that lie on none of them are the crossings of lines that contain a wall. Their number is at most $a_z^2$, and all walls of the layer are among them. For two layers $z\ne z'$ we look for a position $(x,y)$ such that the line in direction $z$ through it is clean and meets a clean line of layer $z$ and one of layer $z'$. The positions to be avoided are at most $a_z^2+a_{z'}^2$ crossings and the positions of the at most $4-a_z-a_{z'}$ walls in the other layers. Since $a_z+a_{z'}\le4$ and both are at most 3, the total $a_z^2+a_{z'}^2+4-a_z-a_{z'}$ is at most $10 < 16$. The value 10 is reached for the pairs $3,1$ and $3,0$. So such a position exists, and the clean lines of directions $x$ and $y$ in all layers lie in one component $H$.

Finally consider a clean line in direction $z$ over $(x,y)$. If some layer contains no wall, the line meets a clean line there. Otherwise every layer contains exactly one wall. Then the line avoids the clean lines of a layer only if it passes through the wall of this layer, which it does not.

(2) Let $c$ be an open cell outside $H$. The three lines through $c$ are not clean, so each contains a wall. Suppose that $c$ has an open neighbour $c'$. It also lies outside $H$. The line through $c$ and $c'$, the two other lines through $c$ and the two other lines through $c'$ have no common cells except $c$ and $c'$. Each of the five contains a wall. This contradicts $\lvert X\rvert\le4$. So all neighbours of $c$ are walls. A cell has three neighbours, plus one for every coordinate in $\lbrace1,2\rbrace$. So at most one coordinate of $c$ lies in $\lbrace1,2\rbrace$, which gives the two cases.

If there were two such cells, their sets of neighbours would lie in $X$. Two different cells have at most two common neighbours. So both would have three neighbours, two of them common. But both would be corners, and corners have distance at least 3 and no common neighbour. ∎

*Proof of Theorem 4.* Let $\lvert X\rvert\le4$. No octant is blocked, so all ports are live and $C(k)=Q$ for every $k$. Every octant has at least four open cells, and at most one of them lies outside $H$. So $H$ meets every octant.

If $H$ meets every face $\Phi_f$, then $H\subseteq E_f$ for all $f$, and (A) and (B) hold. If $H$ misses $\Phi_f$, then $E_f$ has at most one cell and (A) fails. So we have to find the walls for which some $\Phi_f$ consists of walls and possibly of the isolated cell $c$ of Lemma 6.

If all four cells of $\Phi_f$ are walls, then $X=\Phi_f$. Otherwise $c\in\Phi_f$, and $X$ contains all neighbours of $c$ and the other three cells of $\Phi_f$. The four cells of the square $\Phi_f$ are the corner $3k$, two cells with four neighbours and one cell with five neighbours. If $c$ has four neighbours, then $X$ consists of them, but the cell of $\Phi_f$ diagonally opposite to $c$ is not among them. So $c$ is the corner, and $X$ contains its three neighbours $N$ and the diagonally opposite cell $q$. These are four cells, so $X=N\cup\lbrace q\rbrace$.

The 24 walls are different. The faces are planar squares, and the sets $N\cup\lbrace q\rbrace$ are not planar. The set $N\cup\lbrace q\rbrace$ isolates the corner $3k$, so it determines $k$, and $q=3k+(\text{one step towards the centre in each of the two directions other than }d)$ determines $d$. ∎

## 8. Other rules for the byte: proofs of Theorems 5 and 6

**(N1) and (N2) are necessary.** Let an exact window rule be given.

Let $k_f=k_{f'}$. Consider the two situations in which only $b_f$ is open in the body and is the seed, and in which only $b_{f'}$ is open and is the seed. In both runs the body part never changes. The only window neighbour of the lit body cell is $\omega(k_f)$ in both cases. So $\beta_t$ is computed from the window part of $w_t$ in the same way, and by induction both runs show the same bytes and write the same bytes. By Lemma 5 the windows of the two truths are $O(f)$ and $O(f')$. Hence they are equal.

Let $f$ and $g$ be apart with $k_g\in O(f)$, and suppose that $J(f,g)$ is false. Let only $b_f$ and $b_g$ be open and let $b_f$ be the seed. By Lemma 5 the truth contains $\omega(k_g)$ and does not contain $b_g$. If $w_t$ is the truth, then the step of the mother lights $b_g$, so $w_{t+1}$ is not the truth. The run cannot stay at the truth.

**(N1) and (N2) are sufficient.** Let $L=57$. A run is divided into epochs of $L$ rounds. The rule returns the empty byte except at the *epoch ends* $t=jL-1$, $j\ge1$. At an epoch end it returns $\Omega(\beta_t)$. At the first epoch end with $j\ge2$ and $\beta_t=\beta_{t-L}$ it returns $\Omega(\beta_t)$ and repeats this byte forever.

- *What it sees.* At an epoch end the window of $w_t$ is empty, because the previous byte was empty. So $\beta_t$ is the set of octants $k_f$ of the lit port cells $b_f\in w_t$. It is a subset of $\lbrace0,\dots,6\rbrace$.
- *Nothing false is lit in the body.* We show by induction that the body part of $w_t$ lies in $R_B$. Lighting neighbours of lit body cells stays in $R_B$. If a written byte lights an open port cell $b_g$, then $k_g\in O(k_f)=O(f)$ for some $b_f\in R_B$. If $g=f$ or $f$ and $g$ are neighbours, then $b_g\in R_B$. Otherwise $J(f,g)$ holds by (N2), and $b_f,b_g$ are joined in $\Delta$. So $b_g\in R_B$ again.
- *Nothing is missing.* Let $t$ be an epoch end with $\beta_t=\beta_{t-L}=P$. The byte written at $t-L$ lights all open $b_g$ with $k_g\in\Omega(P)$ by round $t-L+2$. After that the body floods for $L-2=55$ rounds with an empty window. The body has 56 cells, so two joined cells have distance at most 55, and the body part of $w_t$ is closed under adjacency of open body cells. It is also closed under the other edges of $\Delta$: if $b_f$ is lit, $b_g$ is open and $J(f,g)$ holds, then $k_f\in P$ and $k_g\in O(f)\subseteq\Omega(P)$, so $b_g$ was lit. It contains $s$. So it is $R_B$.
- *The end.* The rule now writes $\Omega(P)$, which is the window of the truth by Lemma 5. So $w_{t+1}$ is the truth. By the second item it lights nothing new in the body, so the run stays there.
- *It ends.* The sets $\beta_t$ at the epoch ends increase and are subsets of a set with seven elements. So two consecutive ones among the first nine are equal.

**The two additions in Theorem 5.** Let (A) hold and let (B) fail for the ports $f,g$. Then they are apart, $k_g\in C(k_f)=O(f)$, and $J(f,g)$ is false. So (N2) fails. Let $X$ be one of the 24 walls of Theorem 4, for the port $f$. All its cells lie in $\mathrm{Oct}(k_f)$. Choose a port $g$ with $k_g\ne k_f$ and $d_g\ne d_f$. The ports are apart, and all cells of $\Phi_g$ are open and lie in the component $H$ of Lemma 6. So $O(g)=Q$ contains $k_f$, but $H$ misses $\Phi_f$, and $J(g,f)$ is false. ∎

**Proof of Theorem 6.** *Necessity.* (N1) and (N2) are necessary by Theorem 5. Let $P\subseteq\lbrace0,\dots,6\rbrace$. For every $k\in P$ choose one port with octant $k$. Let the chosen port cells be the open body cells, and let all of them be seeds. By Lemma 5 the truth is the set of these cells together with $\omega(\Omega(P))$. When the run has arrived there, the step of the mother shows the byte $P\cup\mathrm{cl}(\Omega(P))$, by Lemma 1. The rule has to answer $\Omega(P)$ for all large $t$. If the byte is the same for $P'$, then the answer is the same.

*Sufficiency.* For $t < 9L$ use the rule above without its repetition clause: return $\Omega(\beta_t)$ at the epoch ends and the empty byte otherwise. For $t\ge9L$ return $\Omega(P)$ if $\beta_t=P\cup\mathrm{cl}(\Omega(P))$ for some $P\subseteq\lbrace0,\dots,6\rbrace$, and the empty byte otherwise. By (N3) this is well defined. By the last item above, two consecutive ones of the first nine epoch ends show the same byte. By the third item the body part of $w_t$ is then $R_B$, and it stays so, because it never shrinks and by the second item never leaves $R_B$. So it is $R_B$ at the ninth epoch end $t=9L-1$. Let $P$ be the set of octants of the port cells in $R_B$. The rule writes $\Omega(P)$ at this moment, so $w_{9L}$ is the truth. From then on it sees $P\cup\mathrm{cl}(\Omega(P))$ and writes $\Omega(P)$ again. ∎

**A rule that does not know the round.** Suppose that all $\Psi_t$ are the same map $\psi$ of the present byte. For such an exact rule (N1), (N2) and (N3) are necessary by Theorem 6. A fourth condition is necessary as well.

- **(N4)** If $P\subseteq\lbrace0,\dots,6\rbrace$ and $P^\ast=P\cup\mathrm{cl}(\Omega(P))$ does not contain 7, then $\Omega(P^\ast)=\Omega(P)$.

*Proof.* The run for $P$ in the necessity part above ends at a word that shows the byte $P^\ast$. So $\psi(P^\ast)=\Omega(P)$. Now choose one port for every octant of $P^\ast$, and let the chosen port cells be the open body cells and the seeds. At the start the window is empty, so $\beta_0=P^\ast$ and the rule answers $\Omega(P)$. The next byte is $P^\ast\cup\mathrm{cl}(\Omega(P))=P^\ast$ again. So the run is constant from round 1 on, with the window $\Omega(P)$. The truth has the window $\Omega(P^\ast)$. ∎

The wall of Section 9.7 satisfies (N1), (N2) and (N3) and violates (N4). So the round number in Theorem 6 cannot be dropped.

**Why "constant from some round on".** A rule that only passes through the truth proves nothing to the mother, and this weaker demand is easier to meet. Take the wall of Section 9.3. Only the octants 0 and 1 are not blocked, and it satisfies (N1) with $O(0)=O(1)=\lbrace0,1\rbrace$ and violates (N2). Let the rule return $\Omega(\beta_t)$ at every epoch end and the empty byte otherwise. Then every run passes through the truth. If no live port cell belongs to $R_B$, all written bytes are empty, and the run floods the body and is the truth from then on. If a live port cell belongs to $R_B$ but $b_{(0,x)}$ does not, then $b_{(0,x)}$ is a wall, because $J((0,x),g)$ holds for all other live ports $g$. For the remaining live ports that are apart $J$ is false. So $R_B$ is the plain flood of $s$ in the body. It is complete at the first epoch end, and the byte $\lbrace0,1\rbrace$ written there completes the truth. If $b_{(0,x)}\in R_B$, then all open live port cells belong to $R_B$. At the first epoch end the flood of $s$ contains a live port cell, because the only additional edges of $\Delta$ join live port cells. The written byte $\lbrace0,1\rbrace$ lights all open live port cells. After the second epoch the body part is $R_B$, and the next byte completes the truth. So in the sense of "equal to the truth at some round" the condition (N2) would not be necessary.

## 9. Examples

The pictures show the layers $z=0,1,2,3$ of the child from left to right. In each layer the rows are $y=0,\dots,3$ from top to bottom and $x$ runs from left to right. A wall is `#`, an open cell is `.`.

**9.1 The book's examples.** In [Section 38.43.3](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s43-chairtile64-parallel-field-execution-vs-turing-tape-pseudo-time.md#sec-ch38-43-3) the child wall is octant 3, the mother has no wall, and the seed is cell 0. A single call with the byte `0x01` and budget 3 returns `0xF7`. The wall is solid, so by Theorem 3 the machine is right. The run ends with all cells but $\omega(3)$ lit, `0xFFFF7FFFFFFFFFFF`, after 9 rounds for $r=0$ and after 7 rounds for $r=1,3,32$.

To show that 31 child rounds may be too few, Section 38.43.2 uses the child wall `0x64782D42E2BF14B9` and the byte `0x01`. The child needs exactly 32 rounds. This has no influence on the final word of the mother. The wall has no blocked octant, so for the mother it counts as no wall at all. It also fills the whole face of the port $(0,x)$, so (A) fails. If this port cell is the only open body cell and the seed, the machine ends with the window byte `0xFF` for every budget. In truth no window cell is reached.

**9.2 A hidden corner.** The wall $X=\mathtt{0x4C00CC0000000000}$ consists of octant 7 without the corner $(3,3,3)$.

```text
....  ....  ....  ....
....  ....  ....  ....
....  ....  ..##  ..##
....  ....  ..##  ..#.
```

Take $M=\emptyset$ and the seed cell 0. The machine ends with `0xFFFFFFFFFFFFFFFF`, and the truth is `0x7FFFFFFFFFFFFFFF`. The 56 cells outside octant 7 form one component, which contains all twelve faces. So $O(f)=\lbrace0,\dots,6\rbrace$ for every $f$, and $J$ holds everywhere. This is the signature of the solid octant 7. By Theorem 2 the machine is right if it is given the wall $\mathrm{inflate}(\lbrace7\rbrace)$ in place of $X$. The error is the fault of the byte $B$ and can be repaired.

**9.3 Two rows.** Let only the rows $\lbrace(x,0,1)\rbrace$ and $\lbrace(x,1,0)\rbrace$ be open, $X=\mathtt{0xFFFFFFFFFFF0FF0F}$.

```text
####  ....  ####  ####
....  ####  ####  ####
####  ####  ####  ####
####  ####  ####  ####
```

The octants $2,\dots,7$ are blocked, and $C(0)=C(1)=\lbrace0,1\rbrace$. The two rows are not adjacent, and each of them meets both open octants. The faces of $(0,y)$ and $(1,y)$ touch only the first row, those of $(0,z)$ and $(1,z)$ only the second, and that of $(0,x)$ both. So (A) holds, and (B) fails for the four pairs of a port in direction $y$ and one in direction $z$. Let only the body cells $b_{(0,y)}=(2,1,2)$ and $b_{(0,z)}=(2,2,1)$ be open, with the indices 38 and 26, and let 38 be the seed. The machine ends with `0x00000C4004000000`, and the truth is `0x00000C4000000000`. The machine enters the window along the first row and leaves it along the second. By Theorem 5 no window rule can avoid this. A lit window bit says that the octant is reached. It does not say by which row, and the step of the mother lights all port cells of the octant at once.

**9.4 No blocked octant.** The same happens for walls without a blocked octant. Let the open cells be the frame of the tile, that is, the cells with at least two coordinates in $\lbrace0,3\rbrace$, without $(0,0,0),(0,1,0),(0,0,1)$, together with the core $\lbrace1,2\rbrace^3$ and the cell $(0,1,1)$. Then $X=\mathtt{0x0660699669870671}$, with 26 cells.

```text
#...  ###.  .##.  ....
###.  ...#  #..#  .##.
.##.  #..#  #..#  .##.
....  .##.  .##.  ....
```

The open cells form two components, the frame and the core with its additional cell. Each meets all eight octants, so (A) holds. The face of $(0,x)$ has only the open cell $(0,1,1)$, which belongs to the core. All other faces contain cells of the frame and none of the core. So (B) fails for the nine pairs that consist of $(0,x)$ and a port that is apart from it. Let only the body cells $b_{(0,y)}=(2,1,2)$ and $b_{(0,x)}=(1,2,2)$ be open, with the indices 38 and 41, and let 38 be the seed. The machine ends with `0xCC00CE4000000000`, and the truth is `0xCC00CC4000000000`.

**9.5 A false window bit.** In the last two examples the false cell lies in the body. The window can also be affected although (A) holds. Open octant 6 in addition to the two rows of Section 9.3. This octant is a component of its own, and its only port is $(6,x)$. Let the body cells $(2,1,2),(2,2,1),(1,2,1),(1,3,1),(1,3,2),(1,3,3)$ be open and let the first be the seed. The false step to $(2,2,1)$ opens the way through the other cells to $b_{(6,x)}=(1,3,3)$. The final window byte is `0x43`, and the true one is `0x03`.

**9.6 A child that needs memory.** Let the face $\Phi_{(0,x)}$ and all of octant 1 be open and everything else be walls, $X=\mathtt{0xFFFFFFFFFF22FF22}$.

```text
.#..  .#..  ####  ####
.#..  .#..  ####  ####
####  ####  ####  ####
####  ####  ####  ####
```

The octants 0 and 1 are open, but there is no path between them. $O(0)=\lbrace0\rbrace$, $O(1)=\lbrace1\rbrace$, and $O(k)=\emptyset$ for $k=2,\dots,6$. (N1) holds. (N2) holds because all faces of the same open octant are joined. (A) fails, so the machine is not always right. It cannot be repaired by another solid wall. If $\mathrm{inflate}(b)$ had this signature, $O(0)=\lbrace0\rbrace$ would force $1\in b$, and then $O(1)$ would be empty. By Theorem 5 an exact rule exists. It needs memory. For $P=\lbrace0,3,5\rbrace$ we have $\Omega(P)=\lbrace0\rbrace$, and for $P'=\lbrace1,2,4\rbrace$ we have $\Omega(P')=\lbrace1\rbrace$. In both cases the byte seen at the end is $\lbrace0,1,2,3,4,5\rbrace$, that is `0x3F`. So (N3) fails. A child that sees only the present byte cannot know whether it has to answer 0 or 1.

**9.7 A child that has to know the round.** Let the octants 0 and 1 and the single cell $(3,3,0)$ be open and everything else be walls, $X=\mathtt{0xFFFFFFFFFF007F00}$.

```text
....  ....  ####  ####
....  ....  ####  ####
####  ####  ####  ####
###.  ####  ####  ####
```

The cell $(3,3,0)$ lies in octant 3 and has no open neighbour. So $O(0)=O(1)=\lbrace0,1\rbrace$, $O(3)=\lbrace3\rbrace$, and $O(k)=\emptyset$ for $k=2,4,5,6$. (N1) and (N2) hold. For (N3) put $P^\ast=P\cup\mathrm{cl}(\Omega(P))$. All sets $\Omega(P)$ are unions of $\lbrace0,1\rbrace$ and $\lbrace3\rbrace$. Octant 0 is not adjacent to 3, so $0\in P^\ast$ exactly if $\lbrace0,1\rbrace\subseteq\Omega(P)$. Octant 7 is adjacent to 3 but not to 0 or 1, and it is never in $P$, so $7\in P^\ast$ exactly if $3\in\Omega(P)$. Hence $P^\ast$ determines $\Omega(P)$, and (N3) holds. For $P=\lbrace0\rbrace$ we have $\Omega(P)=\lbrace0,1\rbrace$, $P^\ast=\lbrace0,1,2,3,4,5\rbrace$, that is `0x3F`, and $\Omega(P^\ast)=\lbrace0,1,3\rbrace$. So (N4) fails.

In words: if only the port cell $b_{(0,x)}$ is open and lit, the child sees `0x3F` at the end and has to answer $\lbrace0,1\rbrace$. If one port cell for each of the octants 0 to 5 is open and lit, the child sees `0x3F` at once and has to answer $\lbrace0,1,3\rbrace$ in the end. A rule that sees the byte alone gives the same answer in both cases. The rule of Theorem 6 is exact for this wall, because it stays silent at first and asks at fixed rounds.

## 10. Literature and what is new

The machine is specific to the book, and we did not find these statements elsewhere. The ideas have relatives.

- E. M. Clarke, O. Grumberg and D. E. Long, *Model checking and abstraction*, ACM Transactions on Programming Languages and Systems 16(5) (1994), 1512–1542, [doi:10.1145/186025.186051](https://doi.org/10.1145/186025.186051). If states are merged into abstract states and two abstract states are joined whenever some of their members are, then reachability in the abstract system contains the true one. Theorem 3(2) is this principle for the blocks of the window.
- P. Cousot and R. Cousot, *Abstract interpretation: a unified lattice model for static analysis of programs by construction or approximation of fixpoints*, POPL 1977, 238–252, [doi:10.1145/512950.512973](https://doi.org/10.1145/512950.512973), and R. Giacobazzi, F. Ranzato and F. Scozzari, *Making abstract interpretations complete*, Journal of the ACM 47(2) (2000), 361–416, [doi:10.1145/333979.333989](https://doi.org/10.1145/333979.333989). The first paper introduces the general method of computing fixed points with summaries of the states. The second studies *completeness*, the case in which such a computation loses nothing compared with the summary of the exact result. Theorem 3(3) decides a question of this kind for one machine. We did not derive it from the general theory.
- A. Botea, M. Müller and J. Schaeffer, *Near optimal hierarchical path-finding*, Journal of Game Development 1(1) (2004), 7–28. A grid map is divided into clusters. The entrances of a cluster are joined by an edge if a path inside the cluster connects them. The graph $\Delta$ of Lemma 5 has the same form, with the relation $J$ as the edges inside one cluster. The method keeps this relation, while the window of the book passes on only the octants.
- T. Hagerup, J. Katajainen, N. Nishimura and P. Ragde, *Characterizing multiterminal flow networks and computing flows in networks of small treewidth*, Journal of Computer and System Sciences 57(3) (1998), 366–375, [doi:10.1006/jcss.1998.1592](https://doi.org/10.1006/jcss.1998.1592). They describe how a part of a flow network that is attached at few vertices can be replaced by another part without being noticed from outside. Theorem 2 is an analogous statement for reachability, with twelve attached cells and eight blocks that are read out.
- B. Bollobás and I. Leader, *Compressions and isoperimetric inequalities*, Journal of Combinatorial Theory, Series A 56 (1991), 47–62, [doi:10.1016/0097-3165(91)90021-8](https://doi.org/10.1016/0097-3165(91)90021-8). They determine the least number of cells within distance 1 of a set of given size in a grid. Lemma 6 concerns only the smallest sets, and the proof above does not use this paper.

Compared with the book, the following is added: the independence of the budget and the reduction of the final word to $B(X)$; the comparison with the fine grid and the criterion (A), (B); the 24 smallest exceptions; and the limits of the eight-bit window with and without memory. Section 38.43 does not compare the final word with the fine grid. The search for literature was limited, and no priority is claimed.

## 11. Finite checks

The proofs do not use a computer. The program compares the statements with direct simulation. Its reference for the truth is a breadth-first flood of the 512 fine cells, built from the definition in Section 2 and not from ports. It needs only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/two-scale-flooding-through-an-eight-bit-window.py
```

It prints one line per check and ends with `62 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time.

| Statement | What is checked |
| --- | --- |
| Section 2, Lemma 1 | The shifts against the definition of the step for every single cell and 1000 sample words. All masks, the twelve ports, the 12 pairs of neighbours and the 54 pairs that are apart |
| Theorem 1 | 600 sample configurations with nine budgets between 0 and 70: final word, number of rounds, nesting of the runs, the run with $r=0$ step by step, $G_{63}=G_{200}$ on sample words |
| Lemma 5, Theorem 2 | 1500 sample configurations for 300 child walls. For 100 walls all twelve sets $O(f)$ and all 54 values $J(f,g)$ are read back from the truth |
| Theorem 3 | 550 child walls, 300 of them near the walls of Sections 9.3 and 9.4: 249 satisfy (A) and (B), 248 violate (A), 53 violate only (B). Every violated condition is turned into a wrong final word. For the 249 walls the 144 port configurations and two samples each agree |
| Theorem 4, Lemma 6 | All 679121 child walls with at most four cells: 8 walls with three cells and 504 with four cells disconnect the open cells, always by isolating one cell; exactly the 24 stated walls violate (A) or (B) |
| Theorems 5 and 6 | The rules of Section 8 on the walls of Sections 9.2 and 9.6 with 78 port configurations and 60 samples each, and on 40 sample walls with (N1) and (N2). 28 of these satisfy (N3); for the other 12 two true final words with the same byte and different windows are found. (N2) fails for the walls of Sections 9.3 to 9.5 and for the 24 walls of Theorem 4. The wall of Section 9.7: (N1), (N2), (N3), the two situations with the byte `0x3F`, and the rule of Theorem 6 on 78 port configurations and 60 samples |
| Section 9 | All words and bytes |

The samples do not cover all child walls and mother walls. For these the statements rest on the proofs. Theorem 4 has both a proof and a complete enumeration.

## 12. What is not settled

- *Towers.* Section 38.48 stacks several levels. All statements here concern one mother and one child. How signatures combine if the child itself has a refined window is not treated.
- *Rules that do not know the round.* For a rule that depends on the present byte alone, the conditions (N1) to (N4) are necessary. Whether they are sufficient is open here.
- *Larger obstacles.* The number of child walls with five or more cells that violate (A) or (B) was not determined, nor the least number of cells of a wall that satisfies (A) and violates (B). The wall of Section 9.4 has 26 cells.
- *The claim of 32 rounds.* That 32 child rounds are enough for every child wall and every byte is a computed statement of the book. It is not used and was not repeated. Only the wall in Section 9.1 was checked, and Theorem 1 uses the bound 63.
