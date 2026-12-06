# Heralded transport of a mixed clock in the Walsh experiment

Run `python3 ch39-heralded-clock-transport.py` from this directory. The script uses exact rational arithmetic, clearing the square roots in congruences and checking success bounds by positivity. It uses the prescribed clock transport and laboratory encoding, with the same clock and spin transport inputs at both observer settings. [Experiment #1122](https://github.com/the-omega-institute/trureturing-experiments/issues/1122) · [Carried-clock encoding #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091) · [Unequal-trace observer #1116](https://github.com/the-omega-institute/trureturing-experiments/pull/1116)

## Uniform success for prescribed congruences

Fix a full-rank side density \(\rho\) and two invertible laboratory transport matrices \(A_s\), for Walsh spin \(s\in\{0,1\}\). The positive matrices \(G_s=A_s\rho A_s^\dagger\) have weights \(w_s=\operatorname{tr}G_s\). The target side states are \(\sigma_s=G_s/w_s\). The acceptance requirement specifies that on every side input \(X\), the unnormalized successful fixed-spin map is proportional to \(X\mapsto A_s X A_s^\dagger\). Uniform probability \(r\) on the prepared \(\rho\) then fixes the proportionality scalar to \(r/w_s\).

A coherent implementation with a single success Kraus operator is
\[
 K=\sum_{s=0}^1 |s\rangle\langle s|\otimes I_4
                 \otimes \sqrt{r/w_s}\, A_s .
\]
The success and failure operators \(K\) and \((I-K^\dagger K)^{1/2}\) form a complete instrument whenever \(K^\dagger K\le I\). The two diagonal control blocks give the sharp upper bound
\[
 r_{\max}=\min_{s=0,1}\frac{w_s}{\|A_s\|_{\rm op}^2}.
\]
This bound also holds with several success Kraus operators. The specified branch map has rank-one Choi matrix when \(r>0\). The Choi decomposition as a sum of positive outer products then forces every successful fixed-spin Kraus operator into the line spanned by \(A_s\). The sum of their squared coefficients is \(r/w_s\), so trace nonincrease on the fixed-spin input imposes exactly the same constraint. The bound concerns implementations of the prescribed branch congruences on all side inputs. A design constrained only by the two output states on a known \(\rho\) may instead use state replacement. The finite instrument is an implementation of supplied matrices. [Contractions and quantum instruments, Buscemi, D’Ariano, and Sacchi](https://arxiv.org/abs/quant-ph/0305180)

## Successful labels and coherence

For a general specimen input with Walsh-spin blocks \(R_{st}\) acting on the spectator, the normalized success output has joint blocks
\[
 R_{st}\otimes\frac{A_s\rho A_t^\dagger}{\sqrt{w_s w_t}}.
\]
The total success probability is \(r\), since the trace on each diagonal branch is \(r\) times its input population and off-diagonal branches contribute zero. For each product Walsh label, success leaves the specimen in its original label and prepares the intended side density. Applying the specimen pinching after that stage gives the product inputs to the conditional whitening experiment. The two Kraus outcomes form a physical instrument even when the conditional density normalization varies with the side input away from the fixed preparation.

Tracing out the clock on success multiplies the coherent \(01\) spin block by \(\gamma=\operatorname{tr}(\rho A_1^\dagger A_0)/\sqrt{w_0w_1}\). Its modulus is the balanced-probe fringe visibility before specimen pinching, with the phase convention set by the lab transport matrices. Multiplying either branch by a phase changes the phase of \(\gamma\). Its magnitude and the heralding bound are invariant. If the successful outcome merges multiple block-diagonal Kraus operators, their two branch coefficient vectors contribute an inner product in place of the product of coefficients. Cauchy–Schwarz bounds the resulting visibility by \(|\gamma|\), attained by the single success Kraus above. [Controlled-unitary visibility #1092](https://github.com/the-omega-institute/trureturing-experiments/pull/1092)

## Same spin transports for two physical observers

Take the base form \(H=\operatorname{diag}(5/4,4/5)\), so \(\rho=\operatorname{diag}(25/41,16/41)\). The two real spin matrices
\[
 S_\pm=\begin{pmatrix}1&0\\ \pm3/5&1\end{pmatrix}
\]
carry the base form by congruence to \(h_\pm=(5/4)I\pm(3/4)X\). Use \(A_\pm=O^{-1/2}S_\pm\) in a laboratory specified by the positive determinant-one observer \(O\). This choice keeps the source preparation fixed and changes the physical observer used to encode the final clocks. Here \(X\) is the Pauli matrix. For \(O=I\), both \(w_s=50/41\). For \(O=(5/3)I+(4/5)X+(16/15)Z\), the weights are \(178/123,322/123\), giving the non-isospectral qubits of the oblique setting in #1116. The matrix \(Z\) is the other marked Pauli axis.

Each Gram matrix \(A_s^\dagger A_s\) has determinant one. If its trace is \(g_s\), its largest eigenvalue is \((g_s+\sqrt{g_s^2-4})/2\). The traces are \(59/25,59/25\) at the midpoint and \(1259/375,1979/375\) for the oblique observer. The exact optimal rates follow by substituting these numbers and their weights into the norm bound. Rational positivity checks enclose the midpoint rate in \([2/3,7/10)\) and the oblique rate in \([9/20,1/2)\). The corresponding squared success-conditioned visibilities are \(256/625\) and \(65536/358225\).

The replay checks the failure completion at the lower witness rates and compares the optimal bounds using both rational endpoints. It verifies the joint success blocks for all eight Walsh labels and the success-conditioned coherence on a balanced probe. It then verifies the conditional whitening outputs at \(\eta=2/5\), using the fixed side-first effects for each observer from #1116. For the two oblique input spins the conditional whitening success is \(8/89\) and \(8/161\). The overall probability on each spin also includes the common preparation herald.
