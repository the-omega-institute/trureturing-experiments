# Largest coordinate distortion of a nested cell at each depth

This note supports two paragraphs of section 30.8.3 of *Geometric Intuition for Quantum Computing*, in the example on four labelled throat readings: "How does the coordinate distortion grow as attention moves deeper into a cell?" and "Does the bound return after depth fifteen?". It is a written proof with an exact integer computation. It is not a Lean verification.

## Statement

A cell is an ordered triple of integer columns $(a,b,c)$. The root cell is $(e_1,e_2,e_3)$. A cell has four children. Digit $i\in\lbrace1,2,3\rbrace$ keeps column $i$ and adds it to the other two, so digit 1 gives $(a,a+b,a+c)$. The central step is $C(a,b,c)=(b+c,c+a,a+b)$. An address of depth $L$ is a word of $L$ such steps. There are $4^L$ addresses, and each gives three column pairs, so $3\cdot4^L$ column pairs carry an address.

For two columns forming a $3\times2$ matrix $B$ let $\kappa(B)$ be the ratio of its singular values and

$$
R(B)=\frac{\operatorname{tr}(B^{\mathsf T}B)}{\sqrt{\det(B^{\mathsf T}B)}}=\kappa(B)+\frac1{\kappa(B)} .
$$

Let $\varphi=(1+\sqrt5)/2$ and $t_L=\varphi^{2L}+\varphi^{-2L}$, so $t_0=2$, $t_1=3$, $t_{L+2}=3t_{L+1}-t_L$. Since $z+1/z$ increases for $z\ge1$, the inequality $R\le t_L$ is the same as $\kappa\le\varphi^{2L}$.

**Theorem.** The bound $\kappa\le\varphi^{2L}$ holds for all $3\cdot4^L$ column pairs of depth $L$ exactly when $L\in\lbrace0,\dots,14,16,17,18,20\rbrace$. At those depths it is attained. At depth 15 the maximum of $R$ is $38639080/\sqrt{419}>t_{15}=1860498$, attained by exactly twelve column pairs.

## The alternating address attains the bound

Start with columns $(e_1,e_2)$ and apply digits $1,2,1,2,\dots$. Each step replaces the older of the two columns by the sum of both, inside the plane spanned by $e_1,e_2$. With the new column first, one step is right multiplication by $Q=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$. This matrix is symmetric with eigenvalues $\varphi$ and $-1/\varphi$, so $Q^L$ has singular values $\varphi^L,\varphi^{-L}$ and $\kappa=\varphi^{2L}$.

## A finite cover of all addresses

*Symmetry.* Permuting the three coordinate axes and the three columns by the same permutation fixes the root cell and permutes the four child rules, because the digits $1,2,3$ are exchanged and $C=J-I$ commutes with permutation matrices ($J$ is the all-ones matrix). Axis permutations do not change $R$. Therefore the three column pairs contribute equally, and it suffices to treat the first two columns and multiply counts by 3. Listing the central child in another cyclic order only relabels columns further down and changes no count.

*Backward completion.* The cell of the address $g_1g_2\cdots g_L$ is the product $A_{g_1}A_{g_2}\cdots A_{g_L}$ of the four matrices $A_1,A_2,A_3,C$, since each step multiplies on the right. Its first two columns are $A_{g_1}\cdots A_{g_L}(e_1,e_2)$. Read the address from its end and keep the $3\times2$ matrix $B=A_{g_{k+1}}\cdots A_{g_L}(e_1,e_2)$. The missing prefix is a product $P$ of $k$ of the four matrices.

*Branch bound.* Let $\kappa(P)$ be the ratio of the largest to the smallest singular value of $P$. Singular value bounds give $\kappa(PB)\le\kappa(P)\kappa(B)$. As $z+1/z$ is increasing for $z\ge1$,

$$
R(PB)\le\kappa(P)\kappa(B)+\frac1{\kappa(P)\kappa(B)}\le\kappa(P)\Bigl(\kappa(B)+\frac1{\kappa(B)}\Bigr)=\kappa(P)R(B).
$$

Moreover $\kappa(P)^2=\lVert P\rVert_2^2\lVert P^{-1}\rVert_2^2\le\lVert P\rVert_F^2\lVert\operatorname{adj}P\rVert_F^2/(\det P)^2$. For $k\le7$ the program computes the maximum of the right side over all $4^k$ prefixes and rounds it up to an integer $U_k$. For larger $k$ it uses $U_k=\min_{1\le j\le7}U_jU_{k-j}$, valid because $\kappa$ is submultiplicative.

*Cover.* Let $m$ be a value of $R^2$ that is a candidate for the maximum. If $R(B)^2U_k < m$, then all $4^k$ completions of $B$ stay strictly below $m$ and the branch is closed with weight $4^k$. Otherwise it is split into four. At $k=0$ the value is compared exactly. All comparisons are between integers. The weights of closed branches and leaves add up to $4^L$, which shows that no address is missed. Starting from $m=t_L^2$ and raising $m$ whenever a larger value occurs, the program obtains the maximum and its multiplicity for every $L\le20$. The maximum is $t_L$ at depths $0$ to $14$, $16$, $17$, $18$ and $20$. At depth 15 it is $38639080/\sqrt{419}$ with multiplicity $3\cdot4=12$. At depth 19 its square is $16293251213326761444/2117$, which exceeds $t_{19}^2$.

## The example at depth fifteen

Along $(2321)^3\,21\,C$ the first two columns of the last cell have squared lengths summing to $38639080$ and cross product $(17,3,-11)$. By Lagrange's identity the Gram determinant is $17^2+3^2+11^2=419$. Finally $38639080^2-419\cdot1860498^2=42629776692724>0$.

## Every depth from twenty-one on

Take the first two columns along $23(2321)^4\,21\,C$, which has depth 21, and continue with $1,2,1,2,\dots$. Each further step replaces the older column by the sum, so the cross product keeps its length and the Gram determinant stays at its value 3005. If $v_{n+1}=v_n+v_{n-1}$ is the resulting vector sequence, then $v_n=\varphi^nx+(-\varphi)^{-n}y$ for fixed vectors $x,y$, and

$$
\lvert v_n\rvert^2+\lvert v_{n-1}\rvert^2=\alpha\varphi^{2n}+\beta\varphi^{-2n},
$$

because the mixed terms $2(-1)^nx\cdot y$ and $2(-1)^{n-1}x\cdot y$ cancel. Hence the trace $T_L$ satisfies $T_{L+2}=3T_{L+1}-T_L$, and so does $E_L=T_L-55t_L$. The program finds $T_{21}=34873400111$ and $T_{22}=89559855327$, hence $E_{21}=1924298321$ and $E_{22}=3297986942$. If $0 < E_L < E_{L+1}$, then $E_{L+2}=2E_{L+1}+(E_{L+1}-E_L)>E_{L+1}$, so $E_L>0$ for all $L\ge21$. As $55^2=3025>3005$, this gives $R=T_L/\sqrt{3005}>t_L$ at every depth $L\ge21$. Together with the finite cover this proves the theorem.

## Replay

~~~sh
python3 -B experiments/quantum-geometry/ch30-s08-notes/nested-cell-distortion-by-depth.py
~~~

Python standard library, about 5 seconds when run on its own (3 seconds of CPU time), 32 checks. The program covers depths 0 to 20 completely, checks both explicit addresses and tests the recurrence through depth 41.

First posted as a discussion comment on the book repository.
