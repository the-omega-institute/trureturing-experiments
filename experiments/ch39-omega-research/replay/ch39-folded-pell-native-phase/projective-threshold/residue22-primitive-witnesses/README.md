# Two exact real Pell witnesses in residue 22

In the fixed Pell laboratory, the nonempty addressed words below attain the
squared Bell threshold $196/25$ at real roots of their primitive degree-13
relations. The parameter is $X=(1-c)/2$ with common retention $0\le c\le 1$.
The block seed is $(4,1,2,0,0)$. The packet uses the fixed Bell reader and
64 chronological gates from native commit
`33b070763fe518b562f133e8d4abe9b2ea54f734`, as archived at experiment commit
`1992cd24c4ec7bb1b2afcec5771ead63512fb7bf`.

| Rows | Zero-based addresses | Interval for $X$ | Irreducibility prime | Roots modulo 25, 125, 625, 3125 |
| --- | --- | --- | ---: | --- |
| `112` | `[0,9,26]` | $(44/479,35/381)$ | 47 | 22, 47, 422, 422 |
| `222` | `[1,0,9]` | $(40/453,37/419)$ | 137 | 22, 47, 547, 1172 |

For each word the replay constructs the full addressed laboratory state over
$\mathbb Z[X]$ using the doubled gate matrices, diagonal-preserving dephasing
and squaring. Both terminal reader signs are +1. Writing $N,T$ for the raw
laboratory reader numerator and trace, the replay verifies the polynomial
identity $5N-14T=-2\lambda XQ_W$ for positive laboratory scale
$\lambda$. The seed is positive semidefinite with positive trace. The real
dephasing is a convex combination of the identity and the diagonal
projection. Squaring and conjugation by an invertible gate preserve positive
trace on the resulting positive semidefinite matrices. The identity gives
$S=14/5$ at a real zero of $Q_W$. The interval endpoints give opposite
exact signs and an interval evaluation of $Q_W'$ proves uniqueness within
each displayed interval.

The original integer replay checks $H_W=-XQ_W$ and the primitivity of each
$Q_W$. At the two primes in the table the reductions have degree 13,
divide $X^{p^{13}}-X$, and have no field root. Since 13 is prime, each
reduction is irreducible. Gauss's lemma transfers the result to the
primitive integer polynomials.

For a physical real $X$ with primitive minimal polynomial $Q$ satisfying
$Q(47)\equiv0\pmod{125}$, any nonempty finite tie must have row word `112` or
`222`. The landed reader transfer forces a matching terminal and
$H_W(X)=0$. Thus $Q\mid H_W$ in $\mathbb Z[X]$ and evaluation at 47 gives a
matching zero modulo 125. The packet closes the raw point-47 product of
block states and the native frame subset automaton, restricting traversal
to prefixes with a possible matching zero modulo 25. It checks every
matching zero among the retained states and enumerates the two accepting
words after proving their productive graph is acyclic. Because the
polynomial $X$ evaluates to a unit at 47, its factor in $H_W=-XQ_W$
is excluded. The possible primitive relations are exactly $Q_{112}$
and $Q_{222}$ up to sign. Each physical root of either relation yields
a tie on its addressed word from the table. The global crossing and its
arithmetic type remain open.

## Replay

Extract the packet ZIP into a fresh directory. Run from the extracted
`residue22-primitive-witnesses` directory with Python 3.11.2 and assertions
enabled. This replay uses only the standard library.

```sh
python3 -IBS replay.py replay-output
```

The replay checks [inputs.json](inputs.json) against everything in
[originals.zip](originals.zip), verifies the R612 carrier, and compares the
graph, terminal ledger and relation checks against their original outputs
and original repeats. It also reruns the failed and corrected focused
checks and the failed terminal count. For failed commands it compares
tracebacks after substituting the original working directory. The new
receipt keeps the traceback bytes as emitted by Python. Each fresh command
records its exact invocation, input snapshots, stdout, stderr and exit
code, with copied input bytes under `replay-output/work/`. The addressed
polynomial and point-47 checks run from [audit.py](audit.py).

The archive uses paths relative to the fixed historical evidence root
recorded in [inputs.json](inputs.json). It preserves the R612
`residue22-classification/PROOF.md`, all 13 original command receipts, the
initial and corrected source snapshots, their input model and proofs, and
the historical exploratory dependencies. The original exploratory cutoff
has exit `-15`. The failed isolated import and failed terminal count have
exit `1`. Both corresponding corrected receipts have exit `0`.
The landed archive pin and original member names record the source of the
copied model and proof inputs.
