# A three-probe test for reference transport across the full spectator space

Use a fixed selected operation \(\Phi\) on a finite spectator system \(A\) and a qubit \(R\). The operation is completely positive and trace nonincreasing. Undo the intended unitary on \(R\) in the output frame. Prepare one full-rank spectator density \(\sigma\), independently of the reference input. Use the three reference probes \(\lvert0\rangle,\lvert1\rangle,\lvert+\rangle\) with the corresponding \(Z,Z,X\) readouts. On every probe keep the absolute weight of the selected record together with the wrong sign. Use the same operation in calibration and production, without giving it a record of which probe or which mixture component was prepared. [Isolated transport test](reference-transport.md)

## What the three probabilities determine

Write Kraus operators of \(\Phi\) as qubit blocks \(K_{j,ba}\) from an input spectator eigenvector \(a\) of \(\sigma\) to an output basis vector \(b\). Take \(p_a\) to be the eigenvalue of \(a\). For a probe \(v\), its wrong-sign weight is
\[
e_v=\sum_{j,a,b}p_a\,|\langle v_\perp\lvert K_{j,ba}\rvert v\rangle|^2.
\]
Every term is nonnegative. If all three weights vanish, every block is scalar by the three-probe calculation. Therefore every Kraus operator has the form \(A_j\otimes I_R\), and \(\Phi=\Psi\otimes\mathrm{id}_R\) for a completely positive trace-nonincreasing spectator operation \(\Psi\). This identity acts on arbitrary joint inputs, including inputs correlated with an additional system. The converse follows directly from the product form.

## A bound for imperfect calibration

Put \(\varepsilon=e_0+e_1+e_+\), and let \(p_{\min}=\min_a p_a\). Define \(A_j\) by taking half the trace of each block. The aligned Kraus stack \(V\) and its projected stack \(W\) with blocks \(A_j\otimes I_R\) are contractions. In fact, \(W\) is the average of the four input and output Pauli conjugations of \(V\) on \(R\). This argument applies to distinct input and output spectator spaces.

Here is the operator-norm estimate on each traceless residual block. In the ordered \(X\) basis, write \(M=\bigl(\begin{smallmatrix}a&b\\c&-a\end{smallmatrix}\bigr)\). Its three-probe loss is \(q=2|a|^2+|b-c|^2/2+|c|^2\). Put \(g=(\sqrt2 a,(b-c)/\sqrt2,c)\). For a unit vector \(u=(\alpha,\beta)\), the matrix \(F_u\) sending \(g\) to \(Mu\) has columns \((\alpha,-\beta)/\sqrt2\), \((\sqrt2\beta,0)\), and \((\beta,\alpha)\). For \(r=|\beta|^2\), the diagonal of \(F_uF_u^*\) is \(((1+5r)/2,1-r/2)\) and the off-diagonal modulus is at most \(3\sqrt{r(1-r)}/2\). Thus \(3I-F_uF_u^*\) has nonnegative diagonal and determinant at least \((1-r)(5-r)\), giving \(\|M\|^2\le3q\).

Cauchy–Schwarz over the input spectator blocks gives \(\|V-W\|^2\le\sum_{j,b,a}\|K_{j,ba}-\operatorname{tr}(K_{j,ba})I_R/2\|^2\le3\varepsilon/p_{\min}\). Expand \(VXV^*-WXW^*\), trace out the Kraus register, and use the inequality \(\|BXC\|_1\le\|B\|\,\|X\|_1\,\|C\|\). Tensoring with an identity leaves the stack operator norms unchanged. For the spectator operation \(\Psi\) with Kraus operators \(A_j\), this proves
\[
\|\Phi-\Psi\otimes\mathrm{id}_R\|_\diamond
\le \min\{2,\;2\sqrt{3\varepsilon/p_{\min}}\}.
\]

The small-error coefficient is sharp. In one spectator sector \(P\) of weight \(p_{\min}\), let the selected operator act by \((1-3t)I+t(2Z-iY)\), with identity on the other sectors. This is a contraction for \(0<t\le 1/3\) and has \(\varepsilon=3p_{\min}t^2\). On \(P\otimes\lvert-\rangle\langle-\rvert\) the expectation of \(P\otimes Z\) is \(6t(1-3t)\). It is zero for any product trial with identity transport on \(R\). The ratio of this distance lower bound to \(\sqrt{\varepsilon/p_{\min}}\) tends to \(2\sqrt3\).

Full support matters. For any spectator density with a kernel, put a controlled \(Z\) on a one-dimensional sector in that kernel. That sector never occurs in the test. With a maximally mixed \(n\)-dimensional spectator, a phase flip confined to one sector gives \(e_+=1/n\) for a unit-weight branch. On an input in that sector with \(R\) in \(\lvert+\rangle\), any product trial with identity transport leaves \(R\) in the plus sector and the true output lies in the minus sector. Their trace-norm difference is at least one. Thus a uniform bound must account for the weight of the least tested spectator sector.

## The folded Bell control

For \(A=ST\), use \(I_{ST}/4\) as the mixture of the four computational-basis preparations. With the calibrated fixed analyzer, the \(X+\) control detects \(CZ_{TR}\) with wrong-sign weight \(1/8\) in the \(\Psi^+\) record. Including the independent \(AB\) click gives \(361/5200\) per upstream-accepted trial. Identity transport gives zero in both rows. This control adds spectator preparations and keeps the three reference readouts.

A spectator-only \(X_S\) passes the reference test. On the correlated input of the joint experiment it changes the \(SR\) Bell click from one to zero. The factorization determines the reference part of the selected map and leaves \(\Psi\) free. A prediction for the joint detector requires either calibrating the spectator operation or retaining the joint readout witness. Native folded geometry must provide the independent preparations, the fixed selected operation, and the regional readout controls.

## Replay

~~~sh
set -o pipefail
python3 -IBS verify_reference_full_support.py | cmp - reference-full-support.replay.json
~~~
