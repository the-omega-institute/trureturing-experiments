# Exact 19.001 leaf accounting

In the laboratory model, G is a real symmetric positive semidefinite operator on ℝ⁵ ⊗ ℝ⁵ of arbitrary rank with the cap (a⊗b)ᵀG(a⊗b) ≤ ‖a‖²‖b‖² for all real a and b. The objective sums the five largest raw eigenvalues, counted with multiplicity and padded with zeros. The merged laboratory theorem excludes the inclusive threshold 19003/1000 on all 211,691 closed leaves, giving the strict upper bound p₅ < 19.003. This experiment replays conservative accounting at the inclusive threshold 19001/1000. The global 19.001 bound and the exact maximum remain open. [Landed laboratory proof](/tmp/ch39-8453-evidence/spectral-19003-polar-closure-root.WRIhrUPy/landed/experiments/quantum-geometry/flat-product-five-by-five-19003.md) · [R169 slot 2 result](/tmp/ch39-8453-evidence/sshx-ten-r169-certificates.obp5tu_g/native-run-root/6b1c296ad4874726d5e6e8ea/attempt-1/result.json)

## Replay

Copy this directory and run the following command from it. Python's standard library is sufficient. The argument names a new output directory.

```sh
python3 -IBS replay.py out
```

The replay verifies SHA-256 and byte lengths for every archived input, joins exact integer endpoints and source indices, reconstructs the three status classes, and checks the two output hashes against native R169 slot 2 before writing `out/ledger.jsonl` and `out/ledger-summary.json`. The first file preserves old exclusion passes, endpoints, supplier and parent identities, and reopened ancestry. The second has exact volumes and endpoint hashes by old pass.

The replay starts from the accepted 19.003 closed partition and inherits the analytic and arithmetic exclusion certificates recorded by the native suppliers. It checks the finite accounting at 19.001, including exact per-parent coverage, boundary contacts, and the reason-259 projector replacement join. Its four package files contain the checker, exact input bytes, source pins, and this note. The original absolute paths in the pins document provenance.

## Closed leaf accounting

| R169 status at 19.001 | Old leaves | Fraction of root coordinate volume |
| --- | ---: | ---: |
| Whole-coordinate exclusion | 58,048 | 9170926281807/17592186044416 |
| Partial cost exclusion | 7,738 | 39935/34359738368 |
| Other pending whole-coordinate certificate | 145,905 | 8421239315889/17592186044416 |

- R165 slot 9 excludes 54,733 old final leaves by covering 1,746 closed R115 residual parents with 134,895 certified bands. This includes 27,404 leaves credited to the R164 polar closure and 27,329 leaves with earlier pass labels.
- R167 slot 3 adds 2,368 old leaves from 28 disjoint residual parents. These comprise 383 R116 projector-support leaves, 1,189 R117 leaves, and 796 R119 leaves.
- R167 slot 0 and the R168 slot 1 projector check account for 947 R113 root leaves. One reason-259 test survives and 11 have projector replacements. The reason-zero rechecks credit 920 stability cases and 15 driver replacements. The 498 unresolved driver cases and 767 other original direct reason-zero cases are among the other pending leaves.
- The 7,738 partial leaves comprise 210 R114 and 7,528 R115 leaves. Three closed cost rectangles per leaf and a fourth rectangle on 138 original probe-4 leaves are counted as partial exclusions. The signed guard applies to 1,283 R115 parents. The R114 leaves have 33 face contacts with the R165 parents. The R115 leaves have 831 point, 3,184 edge and 1,717 face contact pairs with them. These contacts have zero three-dimensional volume. All 153,643 partial or other pending leaves still require full-coordinate certification.

The coordinate root is the closed box [0, 1/4] × [0, 1/2] × [0, 1] in (s, t, r) with integer denominator 838,860,800,000. In the common collision SVD frame, s = √(4 − λ₁), t = σ₄(P)² = σ₅(P)², r = 1 − σ₃(P)², and h = 1/1000 + 3s². The transfers use the same orthogonal coefficient mate, rank-at-most-two skew branch, transpose-related cap, and supported contraction. Cost exclusions carry the physical guards 0 ≤ D < Q, where D = 2 − p₁² − p₂² and Q = 2t − r − h − 43/2000. Their nonnegative costs v, m_b, ℓ have total at most F − h, where F = √((1 − t)r) − √(t(1 − r)) − (r − t). A partial cost exclusion can leave admissible costs over the same coordinate leaf, so coordinate volumes in the table describe ledger classes.

## Provenance

- PR 3266 landed at `c0b76e0dcf278d0ee855f697037af25ade507aba`. Its replay report matches `native-final.json` with SHA-256 `c626b304b006cde0a463209797633733c9c46d46a077d43d01ce649a025d7f5e`. The labeled leaf digest is `042b96ce7771fd58bd0b81375a2945711d0860fa4a75cf95097369828fb7585e`. The report's `by_exclusion_pass`, `additional_certificates.polar_completion_trace.parents` and `physical_polar_closure.selected` preserve the original checkpoint identities. [Merge receipt](/tmp/ch39-8453-evidence/spectral-19003-polar-closure-root.WRIhrUPy/merged-pr.json) · [Landed replay report](/tmp/ch39-8453-evidence/spectral-19003-polar-closure-root.WRIhrUPy/landed-replay.out)
- `pins.json` records the original path, byte length and SHA-256 for each input, including the exact R113 root and R115 residual members of the landed core archive. It records the R169 slot 2 attempt and all 15 supplier attempts checked for COMPLETE, carrier exit 0, and the matching completion sentinel. Where the final batch index replaced a numbered receipt, the manifest preserves both the historical numbered identity and the current indexed attempt. [R169 batch index](/tmp/ch39-8453-evidence/sshx-ten-r169-certificates.obp5tu_g/batch-report.json)
- The later R170 slot 2 and slot 4 receipts cover a strip and an enlarged cost rectangle on the same R115 leaf, parent 6 at outer path `1`. That leaf is already partial in R169. The R171 slot 1 perturbation check concerns the old tests on the same 1,985 R117 and R119 tags that R167 already covers. These results add context and leave the three R169 status counts exact. [R170 slot 2](/tmp/ch39-8453-evidence/sshx-ten-r170-open-monotone.9dx3uj99/native-run-root/6b1c2b66fd8d9329a3d78ece/attempt-1/result.json) · [R170 slot 4](/tmp/ch39-8453-evidence/sshx-ten-r170-open-monotone.9dx3uj99/native-run-root/6b1c2b668ee2a2744c1d50be/attempt-1/result.json) · [R171 slot 1](/tmp/ch39-8453-evidence/sshx-r171-localized-proofs.wuhw2v0x/native-run-root/6b1c2cde7faaa3e14277bd70/attempt-1/result.json)
