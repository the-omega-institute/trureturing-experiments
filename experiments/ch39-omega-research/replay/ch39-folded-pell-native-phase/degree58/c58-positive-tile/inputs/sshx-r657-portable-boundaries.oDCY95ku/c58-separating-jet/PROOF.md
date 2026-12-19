# Chapter 39 degree-58 suffix partitions and phase correction

For the pinned finite Pell model, fix the definite-sheet seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), retention \(1-\eta\), and reader \(B=ZZ+ZX+XZ-XX\). Let \(F_r(\eta,y)\) be the pure-inlet loss for chronological row suffix \(r\), matched at terminal \(y=\log(V/U)\), and let \(G_r(\eta)\) be its stationary value. Write \(s=(10)^{26}21\), \(a=10s\), and \(b=00s\).

## Degree-58 partitions

The two depth-56 suffixes ending in row 1 that attain the degree-57 polynomial are \(a,b\). The degree-57 pruning estimates exclude every earlier loss on further prepending. The depth-56 gap is \([\eta^{58}](G_b-G_a)=g=268435453/2^{112}\). For either parent, prepending a side adds \(u=2^{-116}\) to its degree-58 coefficient and prepending a center adds \(4u\). The children share \(P_{57}\). Their degree-58 coefficients are measured relative to the smallest. Reflection exchanges rows 0 and 1 and reverses \(T\), so it preserves both the loss and terminal phase. [Degree-57 independent ranking and mass transfer](../../sshx-r656-forward-models.3kzpVUKf/c57-uniform-audit/AUDIT.md)

| Depth-57 suffixes ending in 1 | Degree-58 gap | Count including reflections |
| --- | ---: | ---: |
| \(0a,1a\) | \(0\) | 4 |
| \(2a\) | \(3/2^{116}\) | 2 |
| \(0b,1b\) | \(268435453/2^{112}\) | 4 |
| \(2b\) | \(268435453/2^{112}+3/2^{116}\) | 2 |

The strict order of these six branches is \(0a,1a,2a,1b,0b,2b\). The remaining ties separate at degree 59 by \([\eta^{59}](G_{1a}-G_{0a})=335544317/2^{114}\) and \([\eta^{59}](G_{0b}-G_{1b})=1409286129/2^{114}\). The depth-57 pure minimum is \(G_{0a}\) and its reflection. Its degree-58 truncation is

\[
P_{58}(\eta)=P_{57}(\eta)+C_{58}\eta^{58},\qquad
C_{58}=[\eta^{58}]G_a+2^{-116}=
\frac{4722541931852681611495824711233865609168746277957891025481819655738015}{2^{169}}.
\]

For the leading mass increment, use the scaled coordinates \(x=(b_{\rm mass},q,T)/\eta^2\). One prepended side has leading \(x_b=1/64\), and a center has \(x_b=1/16\). At fixed terminal phase the contrasts propagate through each side via \(\eta/4\) on \(x_b\). The penultimate center multiplies \(x_b\) by \(\eta/2\) and kills the leading \(q,T\) contrasts. The terminal loss weight is \(2\eta^2\). Both parents contain 55 sides and that one center, so the resulting coefficients are \(4^{-55}/64=u\) and \(4^{-55}/16=4u\). The same transfer through \(0a\) gives leading coefficient \(2^{-118}\) in degree 59 for a physical side predecessor at equal phase. The exact mixed-inlet match in the certificate checks this coefficient. [Positive attachment and leading mass maps](../../sshx-r656-forward-models.3kzpVUKf/c57-positive/PROOF.md)

## First new phase correction

The stationary phase of each branch has the same coefficients through degree 30. The first term beyond the degree-57 stationary truncation \(Y_{28}\) is

\[
Y_{29}(\eta)=Y_{28}(\eta)+c_{29}\eta^{29},\qquad
c_{29}=\frac{736839821802076641151737173897}{2^{81}}.
\]

At zero defect \(F_r(0,y)=1-(1+\tanh^2(y/2))^{-1/2}=y^2/8+O(y^4)\). Thus its curvature at zero is \(1/4\). For terminal phase \(y=Y_{29}(\eta)+\lambda(\eta)\eta^{29}\) with bounded \(\lambda\), analyticity and stationarity give

\[
F_r(\eta,y)-G_r(\eta)=\frac{\lambda(\eta)^2}{8}\eta^{58}+O(\eta^{59}).
\]

With terminal \(y=Y_{28}\) the degree-58 excess is \(c_{29}^2/8\). Exact fixed-phase matches at \(Y_{29}\) and \(Y_{29}\pm\eta^{29}\) give degree-58 excesses \(0,1/8,1/8\). The independently normalized recurrences agree on each complete matched jet through degree 58. The bank-selected word in the positive degree-57 proof stays at or below its target \(Y_{28}-\eta^{29}\), so its \(\lambda\) satisfies \(\lambda\le-1-c_{29}\). Its 61-address attachment ends in \(0a\) and pulls back \(+B\). For that attachment the degree-58 coefficient at equal stationary phase is \(C_{58}\), and the selected phase adds at least \((1+c_{29})^2/8\) to the degree-58 term. Native attainment through degree 58 on this attachment requires \(y_{\rm end}=Y_{29}+o(\eta^{29})\). With an \(O(\eta^{30})\) phase error it gives \(D=P_{58}+O(\eta^{59})\). [Archived selector](../../sshx-r656-forward-models.3kzpVUKf/c57-positive/PROOF.md#terminal-phase-selection-on-the-61-address-word)

## Rational separation and all-word lower bound

Use the audited radius \(R=2^{-16}\) and cutoff \(\eta_*=1/(2^{30}54^2 124^{54})\). At depth 57, \(114R<1/32\) and \(3/32+114R<1/8\), so the same analytic matching and critical-point bounds apply, with \(|G_r|<3\) on the complex disk. For two branches of common tail length \(j\), their difference is bounded by \(A|\eta|^{j+2}\) with \(A=32\cdot31^j\) for one prepend on each branch and \(A=64\cdot31^j\) otherwise. If their first gap is \(g_0\eta^d\), Cauchy bounds the deviation after dividing by \(\eta^d\) by \(2AR^{j+1-d}\eta\). For an earlier first loss at depth \(r\) and degree \(r+1\), further prepends on both branches add at most \(64\cdot31^r\eta\) to this normalized bound. The 211 inherited pruning tests already include this extension bound. Four new extension tests at depth 56 and all 15 pair tests at depth 57 give a maximum deviation-to-gap ratio of \(961/8748<1/2\) at \(\eta_*\), so every first gap stays positive throughout \(0<\eta\le\eta_*\). Thus a branch which lost before depth 57 stays above \(G_{0a}\), and the other branches have the order in the table. [Analytic estimates and pruning](../../sshx-r656-forward-models.3kzpVUKf/c57-uniform-audit/AUDIT.md#interval-and-taylor-remainder)

The audited incompatible and distant-phase floors remain \(1/5\) and \(2^{-30}\). For words of length at most 56 the short-word floor remains \(1/1000\), using \((3/4)/(1-56\cdot2^{-19})<6/7\). The absolute coefficient sum of \(P_{58}\) at \(2^{-29}\) is below all three floors. For the remaining words match the last 57 rows at their actual terminal phase. The real derivative bounds \((2,1,1,2)\) still apply because \(2^{-13}+57\cdot2^{-19}<2^{-12}\). The depth-57 mass and phase maxima satisfy \(Z_i\le57\eta^2 M_i+114\eta Z_i\) and then \(M_{i+1}\le3\eta M_i\). With \(M_0\le3\) and terminal loss weight at most \(3\eta^2\), the fixed-phase transfer error is at most \(9\cdot3^{57}\eta^{59}\). Taylor's estimate for the pure minimum adds \(6R^{-59}\eta^{59}\). Hence every finite native word, including the empty word, satisfies

\[
D\ge P_{58}(\eta)-(9\cdot3^{57}+6\cdot2^{944})\eta^{59},\qquad 0\le\eta\le\eta_*,
\]

for either \(D=1-S/(2\sqrt2)\) or \(D=1-|S|/(2\sqrt2)\). At \(\eta=0\) this follows from the reader norm. For a compatible word with one of the depth-57 frontier suffixes and bounded phase displacement \(\lambda\) in the stated scaling, the degree-58 excess above \(P_{58}\) is the corresponding partition gap plus \(\lambda^2/8\), with a uniform \(O(\eta^{59})\) remainder in the loss. [Real transfer and reader signs](../../sshx-r656-forward-models.3kzpVUKf/c57-uniform-audit/AUDIT.md#both-reader-signs-and-the-physical-remainder)

## Exact reproduction

The replay uses the two original inputs in place with bytecode writes disabled. Pure stationary jets are calculated in both the \(U=1\) and plus-block-trace charts, including the two parents and all six children. The inlet derivative vanishes through degree 30 in each chart, so the inlet truncation contributes only \(O(\eta^{62})\) to the stationary loss. The replay compares all loss coefficients through degree 59 and terminal phase coefficients through degree 30. It then checks four fixed-phase controls, one reflected stationary jet, the mixed-inlet increment, and the rational ordering and floor margins. [Replay](derive_c58.py) [Exact certificate](c58-certificate.json)

```sh
set -o pipefail
python3 -B derive_c58.py | cmp - c58-certificate.json
```
