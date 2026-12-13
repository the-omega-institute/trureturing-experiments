# Exact copy threshold for two pinched seeds

Use two fixed detector labels. Retain half of the coherence of the pure
seed with amplitudes `(1,t)`. Before normalization the resulting state
has matrix

\[
 S(t)=\begin{pmatrix}1&t/2\\t/2&t^2\end{pmatrix}.
\]

The experiment supplies copies of the pinched state. The source chooses
one of two specified slopes and keeps that choice hidden from the
protocol. The accepted output must be the normalized square of the
chosen state. The success probabilities may differ between the two
inputs. [Chapter 39 Q1](https://github.com/the-omega-institute/trureturing-books/issues/10341#issuecomment-7674970575)

## Two copies fail and three suffice for slopes 1 and 2

Write \(A=S(1)\) and \(B=S(2)\). The ordered comparisons
\((2/9)B\preceq A\preceq(9/8)B\) follow by checking the upper-left
entries and determinants of the two differences. The comparisons
tensorize. Any positive success map on two copies must therefore keep
the ratio of the two output quadratic forms, when evaluated on any two
probes, within a factor \((81/16)^2=6561/256\). The candidate squares
give a larger factor \(260/9\) on probes \((3,-1)\) and \((-1,2)\).
The unknown positive multipliers on the two outputs cancel in this
test.

For three copies, measure all labels. The words `111` and `000` each
have a fixed positive output matrix assigned to them. Their likelihood
ratios between the unnormalized inputs are \(m=1/64\) and \(M=1\).
Let \(A'=A^2/2\) and \(B'=B^2\). The output matrices weighted by their
likelihoods under the unnormalized input \(B^{\otimes3}\) are

\[
 C_m=\frac{M B'-A'}{M-m},\qquad C_M=\frac{A'-m B'}{M-m}.
\]

They are positive definite. The protocol emits normalized \(C_m\) on
`111` with probability \(\operatorname{Tr}(C_m)/64=71/252\), and
normalized \(C_M\) on `000` with probability
\(\operatorname{Tr}(C_M)=61/63\). All other words fail. The emitted
subnormalized outputs on the two matrix rays are \(A'\) and \(B'\).
For the actual trace-one inputs the success probabilities are \(5/32\)
and \(19/125\). This is a trace-nonincreasing measure-and-prepare map.
The fixed pair thus has minimum copy count three.

## Two rational inputs for every finite copy cap

For any specified \(k\ge1\) put \(t=4^{-(k+1)}\),
\(A=S(t)\), and \(B=S(2t)\). Now \(B/8\preceq A\preceq2B\).
Tensoring gives the allowed factor \(16^k\) for target probe ratios.
The probe \((1,0)\) gives a ratio of at least \(1/4\). On
\((-t/2,1)\), the image under \(A\) is \((0,3t^2/4)\), and its
image under \(B\) has first coordinate \(t/2\). Thus the second
probe gives a ratio of at most \(9t^2/4\). The factor between
them is at least \(1/(9t^2)>16^k\). A different pair is supplied for
each copy cap. The general two-state criterion is Hilbert projective
contraction. [Reeb, Kastoryano and Wolf, theorem 21](https://doi.org/10.1063/1.3615729)

Run from the experiment repository root.

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-two-pinched-seed-copy-threshold.py
```

Optional arguments select the finite copy caps for the second test. The
replay verifies the rational matrix comparisons, the two output probes,
the three-copy transition, and its success probabilities. The all-copy
claim follows from the order argument above. [Lean milestone](https://github.com/the-omega-institute/trureturing/issues/43977)
