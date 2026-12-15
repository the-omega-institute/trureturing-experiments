# An exact three-label channel on 37 copies

The promise fixes \(x=1\), retention \(r=4118/4165\), and slopes \(c\in\{21/50,1,50/21\}\). For each label, the input state is
\[
\rho_c=\frac1{1+c^2}\begin{pmatrix}1&rc\\rc&c^2\end{pmatrix}.
\]
One deterministic CPTP map takes each \(\rho_c^{\otimes37}\) to \(\rho_c^2/\operatorname{Tr}(\rho_c^2)\). The map uses the same mixture weights for all three labels.

## Certificate

Decompose 37 qubits into Schur sectors. For each symmetric size \(s=37-2\ell\), the mass at excitation \(h\) is
\[
\left[\binom{37}{\ell}-\binom{37}{\ell-1}\right]p^{37-\ell-h}q^{\ell+h},
\]
where \(p,q\) are the eigenvalues of the promised input. In every active sector \(s\ge 19\), take the no-excitation and one-excitation vectors for the three labels as six columns. The certificate computes their Gram matrix and the Gram matrix of the selected output vectors. Their entrywise quotient is positive definite. It is the Gram matrix of environment vectors. The images formed by tensoring output and environment vectors have the original inner products, giving an isometry on the six-column span. Extend it to the orthogonal complement with fresh flags and a fixed output \(|+\rangle\). The smaller sectors also use \(|+\rangle\). This defines a channel on the full input space.

There are 64 choices of the output directions. The certificate solves the convex interpolation problem over those choices and gives 64 strictly positive common weights that recover all three targets exactly. The audit recomputes the Gram matrices using Hamming-weight coefficients and verifies all 3,840 leading principal minors across the 640 active Gram matrices. It independently verifies the Schur multiplicities, 870 projection identities, the three outputs of each component channel, and the final exact interpolation. As a negative control for this construction, 40 choices fail the leading-minor test at symmetric size 17. A separate [exact threshold certificate](threshold/README.md) proves that 15 copies suffice and 14 cannot suffice.

## Replay

Use Python 3.11 or later without optimization. Both programs use standard-library rational arithmetic. The complete intermediate certificate is 17 MB and can be regenerated from the two scripts.

~~~sh
run_dir=$(mktemp -d)
python3 -B certificate.py > "$run_dir/certificate.json"
python3 -B audit.py "$run_dir/certificate.json" > "$run_dir/audit.json"
cmp expected-audit.json "$run_dir/audit.json"
~~~

The certificate SHA-256 is e5fb315f595f8bff82dd93d081a92b9e7f3a7243f71f04fe5f436214342bb324. The expected audit records the exact density-matrix entries and the individual checks.
