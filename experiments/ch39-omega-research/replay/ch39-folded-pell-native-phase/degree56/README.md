# Chapter 39 · Degree 56

Fix the definite-sheet seed \(ww^{\mathsf T}/10\), with \(w=(2,1,1,-2)^{\mathsf T}\), and the sheet-blind reader \(B=ZZ+ZX+XZ-XX\). Use the 64 zero-based native addresses at revision `33b070763fe518b562f133e8d4abe9b2ea54f734` in chronological order. Each step applies the native gate, pinches with retention \(1-\eta\), and squares and normalizes the payload. Let \(S=\operatorname{tr}(B\rho)\) be the terminal score.

The degree-56 polynomial is
\[
P_{56}(\eta)=P_{55}(\eta)+
\frac{1009562959110155735772433223231972141748200098035491811826114410835}{2^{164}}\eta^{56}.
\]
For every finite addressed word, including the empty word, both \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\) satisfy
\[
D\ge P_{56}(\eta)-(9\cdot3^{55}+6\cdot2^{912})\eta^{57},
\qquad 0\le\eta\le (2^{30}54^2\,124^{54})^{-1}.
\]
For each sufficiently small prescribed real \(\eta>0\), a finite native word has \(S>0\), \(n\eta<92/3\), and \(D_+=D_{\rm abs}=P_{56}(\eta)+O(\eta^{57})\). Taking the two infima over finite words gives the same degree-56 expansion for each as \(\eta\to0^+\). [Uniform proof snapshot](inputs/uniform-proof.md) [Positive proof snapshot](inputs/positive-proof.md)

## Increment from degree 55

At depth 54 the two surviving parents \(s=(10)^{26}21\) and \(t=00(10)^{25}21\) share \(P_{55}\). The stationary loss of \(t\) exceeds that of \(s\) by \(134217725/2^{108}\) in degree 56. For each parent, a side prepend contributes \(2^{-112}\) and a center contributes \(4\cdot2^{-112}\) in degree 56. The resulting order through degree 57 is \(0s,1s,2s,1t,0t,2t\). The degree-57 gaps within the two tied pairs are \(167772157/2^{110}\) and \(704643057/2^{110}\). All 15 pairwise margins pass at the degree-56 cutoff. The largest first-loss pruning error divided by the gap is \(2048/67797\), including restoration through depth 54. Reflection exchanges rows 0 and 1 and negates the minus-sheet axis. [Exact certificate](expected.json) [Degree-55 proof and replay](../degree55/README.md)

The 59-address attachment \((0,10)[0]^3[8]^{52}[1,37]\) ends in \(0s\) and retains the positive reader pullback of the 57-address lift. The old lift ends in \(0t\) and retains its degree-56 gap even at optimal phase. Matching either physical path to its pure inlet at the terminal phase across 55 rows gives the error bound \(9\cdot3^{55}\eta^{57}\). The complex disk of radius \(2^{-16}\) gives the critical-value Taylor error \(6\cdot2^{912}\eta^{57}\). [Attachment, transfer and split](inputs/split-proof.md)

The phase jet extends the inherited \(Y_{27}\) by \([\eta^{28}]Y_{28}=164976090449987497312577313701/(7\cdot2^{77})\). A phase displacement \(\lambda\eta^{28}\) changes the degree-56 loss by \(\lambda^2/8\). After the inherited banks, bank 23 targets \(Y_{28}-\eta^{29}\) using guards of 29 zero rows and tiles of \(2^{23}\) slots. Its one-sided accuracy \(Y_{28}-y_{\rm end}=O(\eta^{29})\) gives an \(O(\eta^{58})\) phase penalty. The sufficient positive-witness cutoff is implicit. The full bank-selected word is covered by the analytic construction. The executable checks the finite selector with a synthetic target, plus exact safeguards, moments, count arithmetic and stationary jets. [Bank 23 and selector proof](inputs/positive-proof.md#bank-23) [Bank 22 proof snapshot](inputs/bank22-proof.md#terminal-phase-selection) [Portable C54 phase proof](../degree54/POSITIVE-PROOF.md)

## Replay

Run from the directory containing `degree54`, `degree55` and `degree56`, with Python 3.11 and Bash.

~~~sh
sha256sum --check --quiet degree56/SHA256SUMS
set -o pipefail
env -u PYTHONPATH -u PYTHONOPTIMIZE LC_ALL=C PYTHONHASHSEED=0 TZ=UTC \
  python3.11 -B degree56/verify_c56.py | cmp - degree56/expected.json
~~~

The verifier runs the portable C55 replay, which regenerates both C54 certificates. It regenerates the C56 positive certificate byte for byte using portable C54 dependencies. It compares all 57 loss coefficients and all 29 phase coefficients to the original positive and uniform certificates and their common split input. The replay recomputes both depth-54 parent jets, all six depth-55 jets and their reflections through degree 57 using the unit-trace and projective row maps with shared exact arithmetic. It reuses the earlier pruning data, verifies the restored margins, and re-enumerates the native graph. The exact phase-offset and matched-mass probes verify the transfer orders. [Replay entry point](verify_c56.py) [Exact output](expected.json)

The sibling C54 and C55 trees are byte copies from the portable baseline. The original mathematical certificates and proof snapshots retain their bytes. The model summaries retain the fields consumed by the verifier. Runnable inputs all resolve within the package. [Source locations and hashes](SOURCES.md) [Input inventory](../SHA256SUMS)
