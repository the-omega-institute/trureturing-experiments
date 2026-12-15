# Precise budgets at the fixed dyadic defect

Fix \(\eta=2^{-30}\), the Pell seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), and the reader \(B=ZZ+ZX+XZ-XX\). Use the 64 native addresses at model revision `33b070763fe518b562f133e8d4abe9b2ea54f734`, chronological left action, and one shared retention \(1-\eta\) before squaring and trace normalization. For \(d\in\{38,39\}\) and either signed or absolute loss \(D\), the window accepts a word when \(|D-P_d(\eta)|\le b\). All bounds below use these conventions. [Model and original theorem](../README.md#all-word-loss-envelope-and-exact-physical-duration) · [P38 coefficients](r644/inputs/c38-jets.json) · [P39 coefficients](r644/inputs/c39-jets.json)

## Exact window shape and certified endpoints

Let \(n=6{,}940{,}592{,}359\). For each choice of \((d,D)\), let \(b_n\) be the minimum error at length \(n\) and \(b_{<n}\) the minimum over shorter words including the empty word. Both minima are attained by finiteness. A length-\(n\) witness is available exactly when \(b\ge b_n\), and every shorter word is excluded exactly when \(b<b_{<n}\). Thus the exact budget set for minimum duration \(n\) is \([b_n,b_{<n})\). The shorter-word witness at \(b_{<n}\) makes its exclusion from the interval strict. [R645 endpoint proof](r646/inputs/r645/EVIDENCE.md)

| Error minimum | Strict lower bound | Strict upper bound |
| --- | ---: | ---: |
| \(b_n\), degree 38 | \(2^{-(1989\cdot2^{n-4}+2379)}\) | \(3443\cdot2^{-200}\) |
| \(b_n\), degree 39 | \(2^{-(1989\cdot2^{n-4}+2439)}\) | \(3443\cdot2^{-200}\) |
| \(b_{<n}\), either degree | \(56367047507451\,\eta^4/10^{16}\) | \(5636707633\,\eta^4/10^{12}\) |

For either loss and either degree, the minimum duration is therefore exactly \(n\) on the common **closed** budget interval
\[
 [3443\cdot2^{-200},\,56367047507451\,\eta^4/10^{16}].
\]
R644 gives the fixed-length upper bound by replacing two last \(A\) pairs by \(F\) pairs in the original near word. R645 uses a length-\(n-3\) witness for the shorter-word upper bound and proves the first strict enclosure of that endpoint. R646 sharpens the lower bounds with an integral height argument and a signed quartic phase and suffix comparison. [R644 witness and count cuts](r644/EVIDENCE.md) · [R645 endpoint certificate](r646/inputs/r645/runs/certificate/stdout) · [R646 proof](r646/PROOF.md)

At length \(n\) and budget at most \(3443\cdot2^{-200}\), every accepted word has \(2{,}107{,}599{,}938\) centers, ends in \(01021\), \(11021\), or \(21021\) up to reflection, and has \(|y-Y_{20}|<163\eta^3/1000\). The remaining integer lags \(J=\sum_i e_ie_{i-1}\) are 4,509,604,103 through 4,509,604,106 inclusive. For the first, third, and fourth of those lags, the error is at least 221, 77, and 2923 units of \(2^{-200}\), respectively. The integral bound in the table applies to the second lag. The exact endpoint values, the minimizing words and the global fixed-retention crossing remain open. [R646 certificate](r646/runs/certificate-final/stdout)

## Original theorem and counterexample

The original closed interval \([2^{-56}\eta^4,2^{-11}\eta^4]\) has minimum duration \(n\) and unique center count \(2{,}107{,}599{,}938\) at that length. In \(b=M\eta^{d+1}\) units it gives \(M\in[2^{994},2^{1039}]\) for C38 and \(M\in[2^{1024},2^{1069}]\) for C39. The original all-word envelope and both budget endpoints are replayed from the parent packet. [Original proof](../README.md#all-word-loss-envelope-and-exact-physical-duration) · [Independent endpoint check](r645-audit/runs/check/stdout)

In the original near word \(C_{2107599937}A^{2335649131}F^{80847060}W_{34}\), replace the last \(2^{28}\) copies of \(A\) by \(F\) immediately before the \(F\) block. The resulting word has the same length, center count, positive reader and winning C38 and C39 suffixes. Its \(y/\eta^2\) lies in \([-125000007,-124999993]10^{-9}\), inside \(|y|\le\eta^2/5\). Its loss exceeds each polynomial by strictly more than \(2^{-11}\eta^4\) for either loss, refuting phase-band sufficiency at the original upper budget. The regression emits the retained JSON, has empty stderr and exits **3**. [Counterexample proof](../README.md#physical-window-counterexample-at-the-dyadic-defect) · [Exact regression record](../runs/physical-window)

## Replay

Place this directory under the existing `shortest-duration` packet and run the following from that packet with Python 3.11 or later and a fresh output path.

```sh
python3 -I -B precise-duration/replay.py replay-precise-local
```

The standard-library replay uses bundled inputs and checks the exact stdin, stdout, stderr and exit for the parent packet and the R644, R645 and R646 certificates. It also reruns R645's independent arithmetic against the fresh parent and least-budget outputs and checks the ordering of the budget bounds with rational arithmetic. Each command records its invocation, input, output streams and exit. The original input, proof and run files retain their original bytes and provenance. Book verification uses hosted CI and Pages. [Replay source](replay.py) · [R646 evidence manifest](r646/evidence.sha256)
