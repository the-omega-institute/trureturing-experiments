# A fixed Pell preparation under the folded-cell gates

The source supplies only the declared Pell seed or a seed from the
declared bank. A seed has definite sheet and real payload coordinates
\((m,n,n,-m)/\sqrt{2h}\), with \(h=m^2+n^2\). Each pure branch uses a finite
word of the 64 folded-cell gates of Appendix J.5 at \(\eta=0\). The gate
addresses are supplied as controls, or their retained labels select the
allowed words. Acceptance and mixing of the completed branches both
finish before the setting. Use the same accepted ensemble in all four
contexts. The detector ignores the sheet and orders the payload slots
as \((1,i,j,k)=(00,01,10,11)\).
[Appendix J.5 gate conventions](https://github.com/the-omega-institute/trureturing-books/blob/dbffb3806abff0345b038d1a06543f289edff88b/books/quantum-geometry/en/appendix-j-s05-klein64-two-sheet-beat.md)

A terminal gate sends the payload quaternion \(q\) to
\(\overline{u q\bar v}\,i\). A binary parity assigns a sign to each
of the four output slots. Put
\(s_0=(1-i-j-k)/2\) and \(s_1=(1-i-j+k)/2\).

| Context | Address \((u,v)\) | Output signs |
| --- | --- | --- |
| \(ZZ\) | \((s_0,s_0)\) | \((-1,1,-1,1)\) |
| \(ZX\) | \((s_0,s_1)\) | \((1,1,-1,-1)\) |
| \(XZ\) | \((s_0,s_1)\) | \((1,-1,1,-1)\) |
| \(XX\) | \((s_1,s_0)\) | \((1,-1,-1,1)\) |

Conjugating each signed diagonal matrix by its gate gives the
displayed tensor-product Pauli parity. These are four contexts of a
joint terminal payload analyzer. Supply the listed address for each
setting, or draw the terminal address independently with positive
probability for each listed address and keep trials with the required label. Retain every slot outcome on the matched
trials. The signed score is \(E_{ZZ}+E_{ZX}+E_{XZ}-E_{XX}\).

## Exact ceiling for each supplied Pell rung

Each native preparation gate is a signed permutation or has all
entries equal to \(\pm1/2\). An integer payload with even coordinate
sum stays integral through one step. Its squared norm stays even,
so its coordinate sum stays even and the argument iterates. A signed
terminal probability difference on such a payload is a sum of signed
integer squares divided by \(2h\). That numerator is even because
the total sum of the squares is \(2h\). Each parity expectation and the
signed CHSH score therefore belong to \((1/h)\mathbb Z\).

The norm of the fixed CHSH operator bounds the score by \(2\sqrt2\).
On a Pell rung write \(b=m^2-n^2+2mn\). The identity preparation
has score \(2b/h\) and \(b^2=2h^2-1\), as in the existing fixed
Pauli replay. Since \(2\sqrt2 h-2b=4/(2\sqrt2 h+2b)<1\), this
preparation attains the largest allowable grid point. The score of a common pre-setting mixture is the weighted average of
the branch scores. Arbitrary real mixture weights preserve the same
absolute bound. For a finite
bank of Pell seeds the largest supplied height \(H\) gives the
attained squared deficit \(4/H^2\).
[Fixed Pauli preparation experiment #3734](https://github.com/the-omega-institute/trureturing-experiments/pull/3734)

| Supplied seed | Maximum absolute score | Positive probabilities for the identity preparation |
| --- | --- | --- |
| \((2,1)\) | \(14/5\) | \((4/5,9/10,9/10,1/5)\) |
| \((5,2)\) | \(82/29\) | \((25/29,49/58,49/58,4/29)\) |

The first supplied seed cannot reach the second pure Pell ray under
these controls. Each rung has a primitive integer payload. An
integer image still has squared norm congruent to \(2\bmod4\),
which excludes a common factor 2. An odd common prime would divide
the initial payload because every gate inverse has dyadic entries.
Collinear primitive integer payloads differ only by sign, so
distinct Pell heights give distinct orbits. These bounds concern the
given source bank, coherent preparation, and the four fixed parities.
[Chapter 39 Q2](https://github.com/the-omega-institute/trureturing-books/issues/10341)

Run from the experiment repository root.

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-preparation.py
```

The exact replay constructs the 64 addresses and closes their 576
payload matrices. It verifies the four parity pullbacks and checks
all group elements on the first seven Pell rungs. The lattice argument
establishes the ceiling for arbitrary finite words and all rungs.
