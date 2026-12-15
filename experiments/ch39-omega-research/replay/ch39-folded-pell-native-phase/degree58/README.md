# Chapter 39 order-58 replay

The independent audit uses absolute source paths. The package launcher binds those paths and the certificate's provenance lookups to local copies in memory. The archived source and expected outputs retain their original bytes. Archived reports contain source-layout links. The links on this page resolve within the package.

## Replay

Run from this directory with Python 3.11, Bash and GNU coreutils.

~~~sh
python3.11 -I -B verify.py
~~~

The verifier checks the package and source manifests, compares three overlapping order-57 reference files directly, and compares the nine regenerated certificate outputs byte for byte. Each computation runs in a separate process with a cleared environment and bytecode writes disabled. Each stage must exit zero with empty stderr. Add `--capture PATH` to save stdout, stderr, and invocation receipts in a fresh directory. [Package manifest](SHA256SUMS.c58) [Order-57 baseline](README.md)

## Order-58 boundary

For the model pinned at revision `33b070763fe518b562f133e8d4abe9b2ea54f734`, both $D_+=1-S/(2\sqrt{2})$ and $D_{\rm abs}=1-|S|/(2\sqrt{2})$ satisfy

$$
D\ge P_{58}(\eta)-(9\cdot3^{57}+6\cdot2^{944})\eta^{59}
\quad\text{for}\quad 0\le\eta\le(2^{30}54^2\,124^{54})^{-1}.
$$

This applies to every finite native address word, including the empty word. The independent audit checks 215 first-loss comparisons and all 15 comparisons among the six frontier suffixes ending in row 1. Their maximum error-to-gap ratio at the included cutoff is $961/8748$. The certificate gives all 59 coefficients in ascending order. [Uniform audit](c58-uniform-audit/AUDIT.md) [Exact audit](c58-uniform-audit/exact-audit.json) [Separating proof](c58-positive-tile/inputs/sshx-r657-portable-boundaries.oDCY95ku/c58-separating-jet/PROOF.md)

For every sufficiently small prescribed positive defect, the bank-24 construction yields a finite word with $S>0$, $n\eta<92/3$, and both losses equal to $P_{58}(\eta)+O(\eta^{59})$. Its selected terminal phase differs from $Y_{29}$ by $O(\eta^{30})$. The checker verifies the exact bank calculations and exercises the finite selector on a synthetic fixture at $\eta=1/2$. The proof supplies the asymptotic existence statement with an implicit cutoff. [Positive proof](c58-positive-tile/PROOF.md) [Witness certificate](c58-positive-tile/certificate.json) [Order-57 bank proof](c58-positive-tile/inputs/sshx-r656-forward-models.3kzpVUKf/c57-positive/PROOF.md)

## Evidence

The replay uses the preceding degree-57 directory and checks its archived certificates against the corresponding local files. Both order-58 source directories are also embedded file for file. [Original positive replay evidence](c58-positive-tile/replay-evidence/) [Original audit replay transcript](c58-uniform-audit/replay.txt)
