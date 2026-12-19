# Chapter 39 degree-57 package

For the pinned model at revision `33b070763fe518b562f133e8d4abe9b2ea54f734`, write `S` for the terminal reader score. The degree-57 polynomial `P57` is given in ascending order in the ranking certificate. Both losses, $D_+=1-S/(2\sqrt2)$ and $D_{\rm abs}=1-|S|/(2\sqrt2)$, satisfy
\[
D\ge P_{57}(\eta)-(9\cdot3^{56}+6\cdot2^{928})\eta^{58}
\quad\text{for}\quad 0\le\eta\le (2^{30}54^2\,124^{54})^{-1}.
\]
The bound includes every finite native address word and the empty word. For every sufficiently small prescribed positive defect, the 61-address construction with the bank-23 prefix gives a word with $S>0$, $n\eta<92/3$ and both losses equal to $P_{57}(\eta)+O(\eta^{58})$. The 59-address attachment from degree 56 also attains the expansion through degree 57. [Ranking and lower bound](RANKING-PROOF.md) [Strict positive witness](POSITIVE-PROOF.md) [Independent uniform audit](AUDIT.md)

The corrected zero-defect loss is $F_a(0,y)=1-\cosh(y/2)/\sqrt{\cosh y}$. Its curvature at zero is $1/4$, giving a degree-58 phase penalty of $\lambda^2/8$ for a leading displacement $\lambda\eta^{29}$. [Root phase audit](degree57-phase-audit.md)

## Replay

From this directory, run with Python 3.11, Bash and the standard command-line utilities `sha256sum` and `cmp`.

```sh
bash verify.sh
```

The replay checks the file manifest and compares five outputs byte for byte. It runs the verified degree-56 replay with its degree-54 and degree-55 dependencies, the degree-57 ranking and positive witness certificates, the independent exact ranking and the assembled uniform audit. The witness verifier exercises the finite selector on a synthetic target. The bank-23 proof supplies the full asymptotic witness. [Manifest](SHA256SUMS) [Degree-56 baseline](../degree56/README.md) [Audit report](expected-audit.json)

## Provenance

The degree-54 through degree-56 directories are the verified baseline. The degree-57 replays use its pinned gate table, chart arithmetic and parent certificates. The archived ranking certificate's `input_sha256` field records the original source inventory, verified during assembly. The manifest covers the new degree-57 files. The degree-56 verifier checks its inherited inputs. The degree-57 ranking, positive witness and independent ranking references are byte copies. The assembled audit reference retains the source conclusion with package-local artifact and proof references.
