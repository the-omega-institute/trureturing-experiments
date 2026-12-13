# One Chair44 label reads the identity class for four Dirichlet functions

Use the positive corner column of the nested native Chair44 supertiles. Register the integer shell \(v_n=(1,1,n)\) to its unit cell, indexed by its lower corner, and retain the root's oriented origin and equatorial frame when reading the shell height. With these choices, the actual cell label along the entire column, starting at \(n=0\), is periodic with period eight:
\[
(27,21,22,83,27,78,77,83).
\]
In particular observing label 21 selects exactly \(n\equiv1\pmod8\). This selects a population using the native cell decoration. The shell arc and the prime-power weight use the transported height. [Chair44 transport and legal column](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7370678422) · [Integer shells and the positive meridional arc](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7370393542)

## Period from the original substitution

The corner child has identity rotation and zero translation, so increasing the corner supertile level gives consistent finite patches. Every finite patch occurs in the legal language. In the paper's numbering, the identity corner unit cell is 21. At levels \(j\ge1\), the horizontal digits of \((1,1,n)\) are both zero. All vertical digits preserve the four possible states below. At level zero the horizontal digits are both one. Each pair in the table is ordered by vertical digit zero and one.

| Parent label | Children for horizontal digits (0,0) | Children for horizontal digits (1,1) |
|---:|---|---|
| 21 | 21, 22 | 27, 21 |
| 22 | 78, 77 | 22, 83 |
| 77 | 78, 77 | 77, 83 |
| 78 | 21, 22 | 27, 78 |

The two higher digits followed by the lowest send every possible coarse state to the displayed label at the corresponding residue. The four-state table follows by reconstructing the owners of doubled chair cells from the primary 24 frames and eight child placements. The replay certifies the period and the predicate for label 21 for every coarse state and low three bits in the transcribed automaton. Two strict roots replay with 49 transitive declarations and zero axioms, importing only OmegaInit.Prelude, OmegaInit.Core and the proof module. The Python checker verifies the transcription against the primary certificate and also reads the first 65536 labels independently from the full digit strings. The centered three consecutive labels distinguish all eight residues. A current label and its successor have only seven distinct pairs. [Original certificate](https://github.com/ioannist/six-birds-tiles/blob/d53d2245bc91c01cf81b6490a1cd6732e7f73bd3/certificates/candidate_certificate.json) · [Table and character check](chair-column-characters.py) · [Strict automaton](OmegaChairColumn.lean) · [Replay](ReplayChairColumn.lean)

## A positive-arc Dirichlet criterion from the observed label

Let \(A_n=\int_n^{n+1}2/(t^2+2)\,dt\). This equals \(\sqrt{2}\) times the angle between successive positive shell rays. Assign the ordinary von Mangoldt weight \(\Lambda(n)\). Put
\[
T_{21}(x)=\sum_{n>x}\mathbf1_{\mathrm{label}(v_n)=21}\,\Lambda(n)A_n,
\qquad E_{21}(x)=T_{21}(x)-\frac1{2x}.
\]
The following are equivalent:

1. Each of the four Dirichlet functions modulo eight has its nontrivial zeros on the critical line, referring for imprimitive characters to the associated primitive functions. The primitive conductors are 1, 4, 8 and 8.
2. Some \(C>0\) makes \(E_{21}(x)\ge-Cx^{-3/2}\log^2(2x)\) for every sufficiently large \(x\).
3. Some \(C>0\) makes \(E_{21}(x)\le Cx^{-3/2}\log^2(2x)\) for every sufficiently large \(x\).

The repository's frozen Dirichlet critical-line input supplies the forward hypothesis. The finite strict roots above cover the chair automaton. This analytic equivalence is a written argument. [Frozen analytic declarations](https://github.com/the-omega-institute/trureturing/blob/5c8ad2e4fe9c52358b14e0e8cc4f13e03266884b/D5/S3/Zeros/GRH.lean#L19) · [Original single-zeta one-sided calculation](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7369913243)

For the forward implication the fixed-modulus prime number theorem under Dirichlet GRH gives \(\psi(x;8,1)=x/4+O(\sqrt{x}\log^2(2x))\). Partial summation against \(w(t)=2/(t^2+2)\) gives a tail \(1/(2x)+O(x^{-3/2}\log^2(2x))\), since \(w'(t)=O(t^{-3})\). Passing to \(A_n\) costs \(O(x^{-2})\) by \(|w(n)-A_n|\ll n^{-3}\) and the Chebyshev bound \(\psi(y)\ll y\) on dyadic intervals. [Prime progressions under GRH](https://arxiv.org/abs/2301.13457)

Conversely, at odd residues \(1,3,5,7\) the four real character rows are \((1,1,1,1)\), \((1,-1,1,-1)\), \((1,-1,-1,1)\) and \((1,1,-1,-1)\). Their sum equals four exactly on the identity class and vanishes elsewhere, with the characters extended by zero at even integers. Thus in its initial half-plane \(\Re s>-1\),
\[
F(s)=\sum_{n\ge2}\mathbf1_{n\equiv1\bmod8}\Lambda(n) A_n n^{-s}
  =-\tfrac12\sum_{\chi\bmod8}\frac{L'(s+2,\chi)}{L(s+2,\chi)}+H(s).
\]
Here \(H\) is holomorphic for \(\Re s>-2\) by locally uniform absolute convergence since \(A_n=2n^{-2}+O(n^{-3})\). At a nontrivial zero \(\rho\) with \(\Re\rho>1/2\), every vanishing function contributes \(-m_\chi/2\) at \(s=\rho-2\). Shared zeros add their multiplicities, so such a pole is visible.

The real-axis input needed for a one-sided converse can be checked here. For real \(u>0\), the two sign rows \((1,-1,1,-1)\) and \((1,1,-1,-1)\) have strictly positive sums in each block of four consecutive odd arguments because \(f(t)=t^{-u}\) is strictly decreasing. In the row \((1,-1,-1,1)\), the block equals \([f(a)-f(a+2)]-[f(a+4)-f(a+6)]>0\) by strict convexity, with \(a=8k+1\). Dirichlet convergence, or Abel continuation, gives positive \(L(u,\chi)\) for all three nonprincipal characters. For the principal character \(L(u,\chi_0)=(1-2^{-u})\zeta(u)\); the alternating zeta series rules out a real zero in \((0,1)\), and the Euler product handles \(u>1\).

For \(\Re s>0\) the Mellin transform of the error is
\[
M(s)=\int_1^\infty E_{21}(x)x^{-s-1}\,dx
    =\frac{F(0)-F(s)}s-\frac1{2(s+1)}.
\]
At \(s=0\) the quotient is removable. At \(s=-1\) the principal pole is canceled by the main term. The real-axis checks make this continuation regular for all real \(s>-3/2\). Under the lower bound add \(Cx^{-3/2}\log^2(2x)\) to the error on its eventual range of positivity. The upper bound uses the same argument on the negative error. The added term has holomorphic transform in \(\Re s>-3/2\), and the omitted finite range is entire. Landau's theorem for the Mellin transform of a nonnegative function forces its abscissa of convergence to be at most \(-3/2\), since any larger finite abscissa would be a real singularity. Consequently \(M\) has no pole with \(\Re s>-3/2\). The unambiguous logarithmic-derivative residues exclude every zero to the right of the critical line, and the primitive functional equations give the asserted critical-line localization. [Landau's positivity argument](https://people.math.harvard.edu/~elkies/M229.22/lsx.pdf)
