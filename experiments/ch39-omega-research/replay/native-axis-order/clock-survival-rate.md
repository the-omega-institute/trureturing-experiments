# Second-order decay of same-trajectory clock agreement

With the same native axis dynamics and calibrations as in the [first-return analysis](pathwise-clock.md), let \(H_m\) be the probability under uniform phase that one permutation aligns the complete fine and paired words of length \(m\). Write \(T_m\) for the probability that this agreement uses a transposition. Conjugation by an axis permutation preserves the model, so each fixed transposition contributes \(T_m/3\). Put \(L=(1-r)^{2m-4}\), where \(r\) is the probability of returning to the previous-but-one axis. For \(m\ge4\) and \(r\downarrow0\), uniformly in \(m\),
\[
 \log(H_m/L)=\tfrac12 m r^2+O(r^2+m r^3),\qquad
 \log(T_m/L)=\tfrac12 m r^2+O(r^2+m r^3).
\]
In particular when \(m r^2\to\theta<\infty\), the survival probability divided by \(L\) tends to \(e^{\theta/2}\). When \(m r^2\to\infty\), its log ratio divided by \(m r^2\) tends to \(1/2\). In either case the specified fixed transposition has one third of the corresponding normalized class probability. These comparisons concern the joint gate program under its specified phase law.

## Which return patterns preserve the calibration?

Denote by \(X_t\in\{0,1\}\) the return decision at native gate \(t\ge3\). Put \(u_j=X_{2j-1}\) and \(v_j=X_{2j}\) for \(j\ge2\). Starting from a native pair \((a,b)\), write \(c=a\oplus b\). For blocks \((u_j,v_j)=00,01,10,11\) the new native pair is respectively \((c,a),(c,b),(a,c),(a,b)\), and the recorded product is respectively \(b,a,b,c\). Thus the coarse word has distinct neighbors precisely when no block is 11. With this restriction, the coarse label two pairs back equals the first axis of the current preceding native pair when \(u_{j-1}=0\), and its second axis when \(u_{j-1}=1\). The table therefore gives the coarse return bit \(u_{j-1}\mathbin{\mathrm{xor}}v_j\). A word with distinct neighbors is determined by its initial pair and its return bits. The fine and coarse records agree up to relabeling exactly when the forbidden blocks are absent and
\[
 X_j=X_{2j-3}\mathbin{\mathrm{xor}}X_{2j},\qquad 3\le j\le m .
\]
The initial permutation is a transposition when \(X_4=0\). Indeed the first coarse pair is then \((c,b)\) and the first fine pair is \((a,b)\). When \(X_4=1\) and the first block is allowed, those pairs are \((c,a)\) and \((a,b)\), giving a three-cycle.

## The contributions of pairs of leaves

The equation at \(j=3\) fixes \(X_6=0\). The remaining equations form two binary trees on indices \(4,\ldots,2m\) with \(2m-1\) omitted. The roots are 4 and 6. Each internal index \(4\le j\le m\) has children \(2j-3,2j\). These two increasing index sequences exhaust the odd and even nonroots without overlap. The two bits \(X_3,X_{2m-1}\) lie outside the trees. Summing them out subject to the block exclusions gives a factor between zero and one, equal to one if \(X_4=X_{2m}=0\). For any assignment of the tree bits the remaining factor, relative to \(L\), is \(x^k\), where \(x=r/(1-r)\) and \(k\) is its number of ones.

For an upper bound drop the block exclusions. At a node let \(Z_0,Z_1\) be the parity-respecting subtree sums with that node fixed to zero or one and set \(q=Z_1/Z_0\). At a leaf \(Z_0=1, q=x\). For children with ratios \(q_1,q_2\) and zero-root sums \(Z_{0,1},Z_{0,2}\),
\[
 Z_0=Z_{0,1}Z_{0,2}(1+q_1q_2),\qquad
 q=x(q_1+q_2)/(1+q_1q_2).
\]
For \(0\le x\le1/2\), induction gives \(q\le x\) everywhere and \(q\le2x^2\) at internal nodes. There are \(b=m-\lfloor(m+3)/2\rfloor\) parents with two leaf children because their smaller child satisfies \(2j-3>m\). The other \(m-3-b\) internal nodes have a child of ratio at most \(2x^2\). Allow either bit at root 4 and require zero at root 6. Multiplying all the zero-root factors gives
\[
 H_m/L\le(1+2x^2)(1+x^2)^b(1+2x^3)^{m-3-b}.
\]

For a lower bound choose any nonconsecutive subset of the last \(b\) parent indices with \(j=m\) excluded. At each chosen parent set both leaf children to one, and set all other tree bits to zero. Every parity equation holds. A selected pair occupies the first decision of block \(j-1\) and the last of block \(j\), so two nonconsecutive parents cannot fill a forbidden block. The end bits \(X_3,X_{2m-1}\) remain unrestricted since \(X_4=X_{2m}=0\). Every assignment has a transposition calibration. The weighted sum \(S_n\) over nonconsecutive subsets of a path on \(n=b-1\) vertices has weight \(x^2\) per chosen vertex. Its initial values are \(1,1+x^2\), and \(S_n=S_{n-1}+x^2S_{n-2}\). Consecutive ratios are at most \(1+x^2\), hence at least \(1+x^2/(1+x^2)\). This proves
\[
 (1+x^2/(1+x^2))^{b-1}\le T_m/L\le H_m/L.
\]
The logarithms of the two bounds equal \(mr^2/2+O(r^2+mr^3)\), since \(b=m/2+O(1)\) and \(x^2=r^2+O(r^3)\). [Exact finite checks and large-length bounds](clock-survival-rate.py)

At \(r=1/4,m=6\) the transposition-class mass is \(32319/262144\) and the adaptive mass is \(36207/262144\). At \(r=1/2048,m=2048^2\) the analytic bounds put the log ratio for both probabilities between 0.50048 and 0.50099.
