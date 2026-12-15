# The exact four-label threshold is 76 copies

At \(x=1\), retention \(r=4118/4165\), and slopes \(21/50,1,50/21,1/2\), the smallest deterministic CPTP conversion to the four normalized squares uses 76 input copies. The first three labels alone have [threshold 15](../three-label/threshold/README.md). Both tasks give the channel the promised family and its parameters. The same channel must act on every label without taking the label as an input.

The state and required output are
\[
\rho(t)=\frac1{1+t^2}\begin{pmatrix}1&rt\\rt&t^2\end{pmatrix},
\qquad
\sigma(t)=\frac{\rho(t)^2}{\operatorname{Tr}(\rho(t)^2)}.
\]
The fourth output has entries \((345387296,171514700,85178921)/430566217\) in order \(00,01,11\).

## Exact lower and upper bounds

Measure Schur sectors. In the sector of symmetric degree \(s=k-2\ell\), the input form is the Dicke representation of \((\det\rho)^\ell\operatorname{Sym}^s(\rho)\) weighted by its multiplicity \(\binom{k}{\ell}-\binom{k}{\ell-1}\). The verifier works in unnormalized Dicke coordinates with diagonal metric \(\binom{s}{j}\). It checks the full input traces and preserves the multiplicity factors in all output pairings. The independent input audit rebuilds all 620,620 matrix entries from computational word overlaps.

At 75 copies the four output tests and 38 slack matrices have a positive rational separation gap greater than \(1.5\cdot10^{-7}\). The slack is the weighted sum of the four output tests tensored with the four input forms, minus the identity on output tensored with the sector's witness. Pairing with any positive Choi matrix and using its trace-preserving marginal proves the lower bound. Discarding copies would extend a channel from a smaller copy count to 75.

At 76 copies the 39 channels on the measured sectors can be applied independently. In 13 sectors the certificate gives a finite-dimensional correction to the completely mixed replacement channel. The correction has zero output partial trace. The reduced positive definiteness check and the exact Gram bound of its embedding give positive Choi matrices on the full sectors, including the complement. The other sectors use the completely mixed replacement channel. Exact pairing with the four inputs gives the specified outputs and trace preservation.

The [stability proof](STABILITY.md) gives an open neighborhood of fixed-copy optimality. Its explicit one-parameter bound allows \(|t_4-1/2|\le2^{-180}\) with the other slopes and retention fixed.

## Replay

Use Python 3.11 or later. The standard-library replays use exact integers and fractions.

~~~sh
run_dir=$(mktemp -d)
python3 -B verify.py > "$run_dir/verification.json"
python3 -B audit_inputs.py > "$run_dir/input-audit.json"
python3 -B check-margins.py "$PWD" > "$run_dir/margins.json"
python3 -B check-radius.py "$PWD" > "$run_dir/stability.json"
cmp expected-verification.json "$run_dir/verification.json"
cmp expected-input-audit.json "$run_dir/input-audit.json"
cmp expected-stability.json "$run_dir/stability.json"
~~~

[Certificate data](certificate.json) · [Chapter 39 roadmap](https://github.com/the-omega-institute/trureturing-books/issues/8453)
