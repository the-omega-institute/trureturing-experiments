# The folded-Pell loss through degree 54

Use the definite-sheet seed \((2,1,1,-2)^{\mathsf T}\), the sheet-blind \(ZZ+ZX+XZ-XX\) reader, and the 64 chronological gates from the pinned native source. Every row uses the same retention \(1-\eta\). Write \(P_{54}(\eta)=\sum_{j=0}^{54} C_j\eta^j\) for the polynomial in the certificate.

For sufficiently small positive real \(\eta\), the infima of \(1-S/(2\sqrt2)\) and \(1-|S|/(2\sqrt2)\) over finite native words both equal \(P_{54}(\eta)+O(\eta^{55})\). The leading new coefficient is
\[
C_{54}=-\frac{6632496616707949123941008999780209100116370008619074818278174021}{2^{158}}.
\]
The [uniform bound](UNIFORM-PROOF.md) uses the physical suffix transfer bound, analytic pruning and the exact ranking of depth-53 pure inlets. Its constant is \(9\cdot3^{53}+6\cdot2^{880}\). The [positive witness](POSITIVE-PROOF.md) matches a depth-53 critical suffix using a native phase construction and attains the expansion with \(n\eta<92/3\).

The two computations agree in all 55 entries. The degree-27 terminal-phase fraction in the prior positive proof has denominator \(3\cdot2^{75}\), as used here and in the exact input data. The degree-53 loss proof uses the phase through degree 26. The included prior proofs document the inherited suffix ranks and the phase brackets.

## Replay

Run the following from this directory with Python 3.11 and without Python optimization. The output is deterministic when the inherited source bytes match the manifest.

~~~sh
sha256sum -c SHA256SUMS
run_dir=$(mktemp -d)
env LC_ALL=C PYTHONHASHSEED=0 TZ=UTC python3 -B verify_c54.py > "$run_dir/positive.json"
env LC_ALL=C PYTHONHASHSEED=0 TZ=UTC python3 -B check_c54.py > "$run_dir/uniform.json"
cmp expected-positive.json "$run_dir/positive.json"
cmp expected-uniform.json "$run_dir/uniform.json"
~~~

The positive replay checks two exact series in distinct coordinates, native gate addresses, phase moments, and the signed bracket. The uniform replay checks the suffix ranking, the derivative bounds, the exact gate graph and all-word transfer. The \(\eta\to0^+\) expansion leaves the fixed-strength global threshold and finite attainment questions open. [Pell model issue](https://github.com/the-omega-institute/trureturing-books/issues/7381)
