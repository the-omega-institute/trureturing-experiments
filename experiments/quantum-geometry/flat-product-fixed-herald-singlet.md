# A fixed local herald for the five-by-five octonion Gram

Take the eight-output multiplication factor \(G\) given by the canonical signed octonion product restricted on both inputs to \(e_0,\ldots,e_4\). Write \(C=G^{\mathsf T}G\) and \(\rho=C/25\), and use its complexification on \(\mathbb C^5\otimes\mathbb C^5\). The octonion norm law gives exact real product flatness. The product table gives raw trace 25 and raw purity 89. [Canonical norm-composition factor](https://github.com/the-omega-institute/trureturing/blob/b4ab34a0138a599860855a554bc8bbf5bffb47bc/D5/S3/Quantum/AURICOmega/Klein64OctantFixedFrames/RealCompositionCompression.lean#L196)

Let \(A\) and \(B\) have the following ordered columns, each divided by \(\sqrt2\).
\[
 A_0=e_0+i e_1,\quad A_1=e_2+i e_3,\qquad
 B_0=e_2-i e_3,\quad B_1=e_0+i e_1.
\]
The resulting \(A\) and \(B\) are isometries from \(\mathbb C^2\) into \(\mathbb C^5\). Their adjoints are the fixed local success maps. For \(v=e_0+i e_1\) and \(w=(0,1,-1,0)^{\mathsf T}\), the unnormalized products in order \(00,01,10,11\) are \(0,2v,-2v,0\). Including both isometry normalizations gives \(G(A\otimes B)=v w^{\mathsf T}\). Writing \(W=A\otimes B\), the success branch is
\[
 W^\dagger\rho W=\frac2{25}ww^\dagger .
\]
Its trace is \(4/25\), and its normalized state is the singlet \(|\psi^-\rangle=(|01\rangle-|10\rangle)/\sqrt2\).

## Optimality for one product success branch

For arbitrary complex local success contractions, let \(A,B\) be their adjoints and let \(p\) be the trace of their success output. Suppose the output upon success is exactly the singlet. Exact real product flatness of the real symmetric raw Gram gives \(C^\Gamma=2I-C\) by double polarization. The replay also checks this equality entry by entry. If \(Q(x,y)=(x\otimes y)^\dagger C(x\otimes y)\), the partial-transpose identity gives \(Q(x,y)+Q(x,\overline y)=2\|x\|^2\|y\|^2\). Each term is nonnegative because \(C\succeq0\). Thus the \(01\) diagonal entry of the normalized-input success output is at most \(2/25\), using \(\|A_0\|,\|B_1\|\le1\). Exact singlet output makes that entry \(p/2\). Therefore \(p\le4/25\), with equality for the fixed maps above.

The two success maps can act before the choices of local Pauli directions. In this finite tensor product model, the conditional correlator is \(-a\cdot b\). The directions \(a_0=z\), \(a_1=x\), \(b_0=(z+x)/\sqrt2\), and \(b_1=(z-x)/\sqrt2\) give absolute CHSH value \(2\sqrt2\). The chapter's remaining geometric task is to construct the two local instruments in distinct spacelike regions and preserve the singlet under preparation and transport. [Chapter composition issue](https://github.com/the-omega-institute/trureturing-books/issues/8449)

## Attainment with two local success outcomes

Each wing uses its filter and the coordinate-conjugate filter as two success outcomes, labeled $+$ and $-$. The corresponding input subspaces are orthogonal and sum to $H=\operatorname{span}_{\mathbb C}(e_0,e_1,e_2,e_3)$. Complete each local instrument with a third outcome $f$ on the $e_4$ line. The unconditional flag probabilities are the following, in units of $1/25$.

| Alice / Bob | $+$ | $-$ | $f$ |
|---|---:|---:|---:|
| $+$ | 4 | 4 | 2 |
| $-$ | 4 | 4 | 2 |
| $f$ | 2 | 2 | 1 |

Accept the four sign pairs. Equal signs give the singlet and opposite signs give $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$. Each wing applies the unitary $J|0\rangle=|1\rangle$, $J|1\rangle=-|0\rangle$ on its own minus outcome. One application sends $|\Phi^+\rangle$ to the singlet up to phase. Two applications preserve the singlet up to phase. Both wings draw their measurement settings after the accept bit and local corrections. The joint setting law conditional on the upstream record and an accepted herald is the prescribed product law. All four accepted pairs give the same normalized singlet, with total probability $16/25$.

## Optimality for finite fixed local instruments

Use one copy of $\rho$ and one fixed finite instrument per wing, with local quantum maps applied before the wings exchange flags. Allow a predetermined acceptance rule on the flag pairs and local output unitaries chosen from the flags. Every positive accepted pair must give a pure maximally entangled two-qubit output before these unitaries. Each coarse outcome can be refined into its Kraus terms. Its output density is a sum of positive matrices supported on one line, so each positive summand is supported on the same line. Refinement preserves the success sum. Let $A_a,B_b:\mathbb C^2\to\mathbb C^5$ be the adjoints of the refined maps with accepted partners. Their effect budgets are $\sum_a A_aA_a^\dagger\preceq I_5$ and $\sum_b B_bB_b^\dagger\preceq I_5$. A classical seed may select the pair of instruments before the trial if the conditional input given each seed is the same $\rho$.

Write $p_{ab}$ for the unconditional probability of an accepted pair. In output bases giving a singlet, the $01$ and $10$ diagonal entries are both $p_{ab}/2$. Write $a_0,a_1$ and $b_0,b_1$ for the columns in these bases. The product bound above and the arithmetic-geometric mean inequality give

$$
25p_{ab}
\le 4\min\bigl(\|a_0\|^2\|b_1\|^2,\|a_1\|^2\|b_0\|^2\bigr)
\le \operatorname{tr}(A_aA_a^\dagger)\operatorname{tr}(B_bB_b^\dagger).
$$

Put $e=e_4$ and let $P_H$ project onto $H$. The signed table gives the following product identity for $u,v\in H$. The tilde is quaternion conjugation extended complex linearly, so it negates the $e_1,e_2,e_3$ coefficients and preserves the $e_0$ coefficient.

$$
(u+\alpha e)(v+\beta e)=uv-\alpha\beta e_0+(\beta u+\alpha\widetilde v)e.
$$

The output splits as $H\oplus He$. In a positive accepted pair the local maps have rank two by the output Schmidt rank. The four pairwise column products span a single line because their Gram matrix is the rank-one output times $25$. If exactly one range lies in $H$, take a column outside $H$ on the other wing. Its two products with the independent columns in $H$ project to independent vectors in $He$, contradicting the line condition.

Fix Alice's flag $a$. If $\operatorname{ran}A_a\subseteq H$, the positive accepted Bob partners have their ranges in $H$. Their effects sum to at most $P_H$, of trace four. The trace-product bound gives $25\sum_b p_{ab}\le4\operatorname{tr}(P_H A_aA_a^\dagger)$, summing over accepted partners.

If the range of $A_a$ has a nonzero $e$ component, choose orthonormal output bases with $a_0,b_0\in H$, $a_1=u+\alpha e$, and $b_1=v+\beta e$ for each positive accepted partner. Here $\alpha,\beta\ne0$ and Alice's basis is fixed across the partners. The $He$ component of $a_0b_1$ is $\beta a_0e\ne0$. The common line therefore meets $H$ only at zero, and $a_0b_0=0$. Both output marginals are $p_{ab}I_2/2$ in these bases. The vanishing $00$ diagonal forces the $01$ and $10$ diagonals to equal $p_{ab}/2$ and the $11$ diagonal to vanish. Hence $a_1b_1=0$. Its $He$ component gives

$$
b_1=-\frac{\beta}{\alpha}(\widetilde u-\alpha e).
$$

All such $b_1$ lie in a fixed line. Testing Bob's effect budget on a unit vector in this line gives $\sum_b\|b_1\|^2\le1$. The $01$ diagonal then gives $25\sum_b p_{ab}\le4\|a_0\|^2\le4\operatorname{tr}(P_H A_aA_a^\dagger)$. The same inequality holds when $a$ has no positive partner, since its success sum is zero. Summing over Alice and applying her effect budget to $P_H$ gives $25\sum_{a,b}p_{ab}\le4\operatorname{tr}(P_H)=16$. The bound holds after averaging over any allowed seed.

The model allows comparison of classical flags and the specified output unitaries before the measurement settings. It fixes the local quantum maps before any flag exchange and uses no additional shared quantum state. The geometric problem is to realize the input state, local instruments, and herald timing in the chapter's spacetime construction. [Chapter composition issue](https://github.com/the-omega-institute/trureturing-books/issues/8449)

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-fixed-herald-singlet.py
~~~
