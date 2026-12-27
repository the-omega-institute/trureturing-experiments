# Two queries cannot decide the depth-three Robin minimum

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the sentence "at depth 3 two queries do not suffice, even with quantum memory and arbitrary intermediate control; a 234-term integer certificate cancels the left sides of the equations that two queries must satisfy, while the right side equals 10".

## 1. Setting

Write a quaternion as $w+xi+yj+zk$ and identify it with the column $(w,x,y,z)^T\in\mathbb R^4$. Let $v_0,\dots,v_7$ be the eight half-unit quaternions $(1\pm i\pm j\pm k)/2$, with the signs of $i,j,k$ running through $(+,+,+),(+,+,-),\dots,(-,-,-)$ in lexicographic order, $+$ before $-$. For $d=8a+b$ with $0\le a,b\le7$ the gate $U_d$ is the real orthogonal $4\times4$ matrix of $x\mapsto v_a\,x\,\bar v_b$. These are the 64 bilateral gates used by `replay/robin-hurwitz-products.py`.

The constant word $(d,d,d)$ of depth 3 has address $q_d=64^3+d(64^2+64+1)$. Write $R(n)=e^\gamma\ln\ln n-\sigma(n)/n$. On the ray $64^kq_d$ the minimum of $R$ is reached at the first $k$ with $H_k\ge B_k$, where $H_k$ is the ruler gain and $B_k$ the divisor gain of the next frame (section 22.4 proves this: $H_k/B_k$ grows by a factor of more than 32 per frame). Call $d$ a *parent* word if this first $k$ is 0 and a *next-frame* word if it is 1. The program finds 20 parent words and 44 next-frame words, and no other value of $k$.

## 2. The query model

The unknown gate $U=U_d$ acts on a four-dimensional query register. The algorithm also holds a workspace of any dimension. It prepares any state, applies $U\otimes I$, applies any isometry, applies $U\otimes I$ again and then measures. Intermediate measurements and classical control are absorbed into the isometry by the usual purification. The algorithm is *exact* if its output equals the class of $d$ (parent or next-frame) with probability 1 for every $d$.

## 3. Necessary linear equations

Write the initial state as $\sum_{d=0}^{3}\lvert d\rangle\lvert x_d\rangle$ with workspace vectors $x_d$. Here $d$ is a coordinate of the query register, not a gate name. Let $V$ be the isometry between the queries and define $z_{bcd}=(\langle b\rvert\otimes I)\,V(\lvert c\rangle\lvert x_d\rangle)$. Since $U$ is real, the final state is

$$
\psi_U=\sum_{a,b,c,d}U_{ab}U_{cd}\,\lvert a\rangle\lvert z_{bcd}\rangle .
$$

Put $X_{bcd,b'ef}=\operatorname{Re}\langle z_{bcd},z_{b'ef}\rangle$ and $\rho_{df}=\operatorname{Re}\langle x_d,x_f\rangle$. Both matrices are real and symmetric. They satisfy the following equations.

1. **Isometry.** $V$ preserves inner products, so $\langle V(\lvert c\rangle\lvert x_d\rangle),V(\lvert e\rangle\lvert x_f\rangle)\rangle=\delta_{ce}\langle x_d,x_f\rangle$. Expanding the left side in the basis $\lvert b\rangle$ and taking real parts gives $\sum_bX_{bcd,bef}=\delta_{ce}\rho_{df}$. There is one equation for each unordered pair of indices $(c,d),(e,f)$, which gives 136 equations.
2. **Normalization.** $\sum_d\rho_{dd}=1$.
3. **Exactness.** Let $E$ be the projector of the final measurement onto the answer "parent". Exactness gives $E\psi_{U_i}=\psi_{U_i}$ for a parent word $i$ and $E\psi_{U_j}=0$ for a next-frame word $j$. Hence $\langle\psi_{U_i},\psi_{U_j}\rangle=0$, and in particular
$$
\operatorname{Re}\langle\psi_{U_i},\psi_{U_j}\rangle=\sum_a\sum_{b,c,d}\sum_{b',e,f}U^{(i)}_{ab}U^{(i)}_{cd}\,U^{(j)}_{ab'}U^{(j)}_{ef}\,X_{bcd,b'ef}=0 .
$$
There are $20\cdot44=880$ such equations.

The unknowns are the upper triangles of $X$ ($64\cdot65/2=2080$ entries) and of $\rho$ (10 entries). All equations are linear in these 2090 real numbers. They are necessary conditions only, and they hold for a complex workspace of any dimension. The same equations are necessary when the two candidate classes are revealed only after both queries, because every cross-class pair must still be perfectly distinguishable.

## 4. The certificate

The file `../replay/robin-two-query-dual.txt` assigns an integer weight to some of the 1017 equations. Line `r w` gives weight $w$ to equation $r$. Rows 0 to 879 are the exactness equations, ordered by the larger gate number and then the smaller one, both increasing, skipping pairs of the same class. Rows 880 to 1015 are the isometry equations, ordered lexicographically on pairs $h\le k$ of $h=4c+d$, $k=4e+f$. Row 1016 is the normalization.

The program forms the weighted sum of the left sides minus the right sides. It finds:

- 234 weights, 147 of them on exactness rows, and weight 10 on the normalization;
- every coefficient of the 2080 Gram unknowns and of the 10 density unknowns is exactly zero;
- the weighted right sides add up to $10\cdot1=10$.

So any solution would give $0=10$. Hence no strategy satisfies all equations, and two queries cannot decide the class exactly.

## 5. A quantitative version

Every strategy satisfies the isometry and normalization equations. So the identity of section 4 reads $\sum_{r<880}w_r\operatorname{Re}\langle\psi_{U_i},\psi_{U_j}\rangle_r=-10$ for every strategy. The exactness weights have $\sum\lvert w_r\rvert=306$, so some cross-class pair has $\lvert\langle\psi_{U_i},\psi_{U_j}\rangle\rvert\ge10/306=5/153$. If that pair were named after the queries and given equal priors, the error of the best measurement would be at least $(1-\sqrt{1-(5/153)^2})/2\approx2.67\times10^{-4}$ (Helstrom bound for two pure states).

## 6. What the program checks

`two-query-depth-three-dual.py` uses python-flint 0.9.0 for the Robin comparisons and exact integers and fractions for the equations. It rebuilds the gates from the quaternion formula, the 20/44 split, every equation of section 3 and the cancellation. It does not import the replay that produced the certificate. The certificate itself was found by solving the linear system; checking it only requires the sums above. It prints `PASS 13 checks`.

First posted as a discussion comment on the book repository.
