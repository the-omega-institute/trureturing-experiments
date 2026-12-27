# Eight-symbol labels for the 64 three-frame parents

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: "with eight classical symbols and no shared randomness, ... the best worst-case success of error-free identification after the candidate pair is revealed is exactly $1/4$ ... with eight real amplitudes, the $64$ sign vectors with positive first coordinate and an even number of minus signs, divided by $\sqrt8$, give at least $1/2$ ... for arbitrary real eight-dimensional pure states the optimum lies in $[1/2,1-1/\sqrt5)$."

## The task

Each of $64$ gate names $i$ is sent once as a label: a symbol drawn from a distribution $P_i$ on eight symbols (no shared randomness), or a pure state $\psi_i$. Afterwards a pair $\{i,j\}$ containing the true name is revealed. The decoder may answer "undecided" but must never name the wrong member of the pair. The figure of merit is the minimum over ordered pairs $(i,j)$ of the probability that the true name $i$ is identified against the alternative $j$.

## 1. Classical symbols: exactly $1/4$

Let $S_i$ be the support of $P_i$. Against $j$, the decoder can name $i$ only on symbols outside $S_j$, and doing so on all of them is error-free; so the success is $P_i(S_i\setminus S_j)$.

*Achievability.* Give the names $64$ distinct four-element subsets of the eight symbols (there are $70$) and sample uniformly. Two distinct four-sets differ in at least one symbol, so the success is at least $1/4$, with equality when they share three.

*Upper bound.* Suppose every success exceeds $1/4$. Then no $S_i$ is contained in another $S_j$. If $|S_i|\ge4$, delete a symbol of least $P_i$-mass (at most $1/4$) to get $S_i'$; otherwise $S_i'=S_i$. If $S_i'\subseteq S_j$ for some $j\ne i$, then $P_i(S_i\setminus S_j)$ is at most the deleted mass, at most $1/4$, which is excluded. So $S_i'\not\subseteq S_j$, hence $S_i'\not\subseteq S_j'$, and both $\{S_i\}$ and $\{S_i'\}$ are antichains of $64$ sets.

For an antichain $\mathcal F$ on $n$ points, $\sum_{A\in\mathcal F}1/\binom n{|A|}\le1$ (the LYM inequality; D. Lubell, *J. Combin. Theory* 1 (1966), 299, [doi:10.1016/S0021-9800(66)80035-2](https://doi.org/10.1016/S0021-9800(66)80035-2)): in a uniformly random ordering of the points, $A$ is an initial segment with probability $1/\binom n{|A|}$, and at most one member of an antichain is an initial segment. Averaging the inequality for the two families gives $\sum_iw(|S_i|)\le1$ with $w(k)=\frac12\bigl(1/\binom8k+1/\binom8{k'}\bigr)$, $k'=k-1$ for $k\ge4$ and $k'=k$ otherwise. The least weight is $w(4)=w(5)=\frac12(1/70+1/56)=9/560$, so at most $\lfloor560/9\rfloor=62$ names fit, a contradiction. $\square$

## 2. Real amplitudes

For two pure states with overlap $s=\langle\psi_i\mid\psi_j\rangle$, every error-free measurement has $\min(p_i,p_j)\le1-|s|$, and $1-|s|$ for both is attained (the Ivanovic–Dieks–Peres measurement). Proof of the bound: let $E_i,E_j,E_?$ be the effects; $\langle\psi_j|E_i|\psi_j\rangle=0$ and $E_i\ge0$ give $E_i\psi_j=0$, and likewise $E_j\psi_i=0$; then $\langle\psi_i|E_?|\psi_j\rangle=s$, $\langle\psi_i|E_?|\psi_i\rangle=1-p_i$, $\langle\psi_j|E_?|\psi_j\rangle=1-p_j$, and Cauchy–Schwarz for $E_?\ge0$ gives $|s|^2\le(1-p_i)(1-p_j)$. So the figure of merit for real unit vectors $u_i$ is $\min_{i\ne j}(1-|g_{ij}|)$ with $g_{ij}=u_i^{\mathsf T}u_j$.

*At least $1/2$.* The $64$ vectors in $\{\pm1\}^8$ with first coordinate $+1$ and an even number of minus signs differ pairwise in $2$, $4$ or $6$ coordinates, so after division by $\sqrt8$ their inner products are $1/2,0,-1/2$.

*Strictly below $1-1/\sqrt5$.* Let $u_1,\dots,u_N$ ($N=64$) be real unit vectors in $\mathbb R^8$, $G=(g_{ij})$, and $T_i=u_iu_i^{\mathsf T}-I/8$ in the $35$-dimensional space of traceless symmetric matrices, with $\langle T_i,T_j\rangle=g_{ij}^2-1/8$ and $\|T_i\|^2=7/8$. For a positive semidefinite Gram matrix of rank at most $r$, $\sum_{ij}(\text{entry})^2\ge(\text{trace})^2/r$. Applied to the Gram matrix of the $T_i$ and to $G$,
$$\sum_{ij}(g_{ij}^2-1/8)^2\ge\frac{(7N/8)^2}{35},\qquad\sum_{ij}g_{ij}^2\ge\frac{N^2}8.$$
With $f(x)=x^4-x^2/5=(x^2-1/8)^2+x^2/20-1/64$ these give $\sum_{ij}f(g_{ij})\ge N^2/80$. If every off-diagonal $|g_{ij}|\le1/\sqrt5$, those terms have $f\le0$, while the diagonal contributes $Nf(1)=4N/5=N^2/80$. So equality holds throughout: $G$ has all nonzero eigenvalues equal, hence $G^2=8G$, and every off-diagonal $g_{ij}\in\{0,\pm1/\sqrt5\}$. Then $A=\sqrt5(G-I)$ is an integer matrix with $A^2=35I+6\sqrt5A$. Some off-diagonal entry of $A$ is nonzero (otherwise $G=I$ has rank $64>8$), and there the left side is an integer and the right side irrational. So some pair has $|g_{ij}|>1/\sqrt5$. By compactness of the configuration space the optimum is attained, hence it is strictly below $1-1/\sqrt5$. $\square$

## What the program checks

`eight-symbol-labels.py` uses only the Python standard library and runs in under a second. It checks the worst case $1/4$ for $64$ distinct four-sets, the weights $w(k)$ and their minimum $9/560$, the count $62$, the permutation proof of LYM on all $167$ nonempty antichains of a four-point set, the $64$ sign vectors and their inner products, the dimension $35$, $\|T_i\|^2=7/8$, the identity for $f$, the equality $N^2/80=Nf(1)$ at $N=64$, and the coefficients of $A^2=35I+6\sqrt5A$. It prints `PASS 13 checks`.
