# Residual Pell suffix pairs for Book #8453

At the full accepted fixed-strength tail crossing \(\tau\), a rooted weak hit has squared Bell score \(H_w(\tau)\ge196/25\). The `2322…` suffix pair has no weak hits at any depth \(d\ge74\). The `1322…` pair has no weak hits at depths 74–83. At depths \(d\ge84\), a weak hit in that pair must have one of the 18 preceding nine-row contexts in the receipt and
\[
|\log R_w\(\tau\)-\log R_{*,L}\(\tau\)| < 2.9\cdot10^{-47}.
\]
Here \(R_{*,L}\) maximizes the original admitted comparator \(L\). Steering reaches the narrowed closed ratio window at each fixed strength in the bracket for every sufficiently large compatible depth. At \(\tau\) the construction can also target the strict log-radius neighborhood of the actual optimizer. Whether a remaining word satisfies the score threshold at the crossing stays open. The receipt also records steering for the old, wider `2322…` ratio condition. [Frozen proof](archive/sshx-r561-freeze-and-structure.9wk3sANQ/two-residual-suffix-pairs/proof.md) · [Exact receipt](archive/sshx-r561-freeze-and-structure.9wk3sANQ/two-residual-suffix-pairs/residual-receipt.json)

## Premises and evidence

Use the definite-sheet seed \(qq^{\mathsf T}/10\) with \(q=(2,1,1,-2)\), or chart \((R,s^2,t,h)=(3/4,0,0,0)\), with root tag 0. The 64 native J.5 addresses act by pinching then trace-normalized squaring at one retention \(c=1-\eta\) per chronological word. The readout is the fixed sheet-blind \(ZZ+ZX+XZ-XX\). At even depth the displayed physical suffixes end at tag 4. At odd depth exchange rows 1 and 2 in the suffix and context for tag 10. This exchange preserves \(R,s^2,t,H\) and reverses \(h\). [Inclusive endpoint proof](archive/sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/depth119-to-122-endpoint/PROOF.md) · [Depth-119 audit](archive/sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/strict-119-port-audit/AUDIT.md)

The localization starts from \(H_w(\tau)\ge196/25\), including equality. At \(x=\log R_w(\tau)\) and the earlier strength `α < τ`, the matched guide gains at least \(2[e(\tau)-e(\alpha)]/5>0\) in log score, with \(e(\eta)=\eta/(2-\eta)\). Strictly negative signed uppers and a closed ratio cut leave 58 length-74 pairs for any older prefix. The inherited outer window \(J^+\) has numerators \(340812054696626934419691248504601621552\) and \(340812054696626934419691248567679116636\) over \(2^{128}\). The exact closed strength bracket is in the receipt. The proof inherits the invariant box, matched score transfer, exact-tag tail admission, curvature and steering lemma. [Endpoint data](archive/sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/depth119-to-122-endpoint/endpoint-data.json) · [Independent cut counts and signs](archive/sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/strict-119-port-audit/independent-audit.json) · [Steering proof at the experiments pin](https://github.com/the-omega-institute/trureturing-experiments/blob/ee58c7288d659e0cab908bf3742f634d098b9837/experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/asymptotic.md)

The admitted period-`31` profile ending in `31132231` followed by the literal `1322…` suffix exceeds \(L\) by at least \(363922743837628/10^{100}\) throughout \(J^+\). At one preceding row, the largest `2322…` upper is \(347965344695848/10^{100}\). The nine-row `1322…` upper is \(363922753451173/10^{100}\). Direct rooted checks handle the bare `2322…` word and the surviving `1322…` words through depth 83. The receipt retains every tested context and its enclosure, the optimizer bracket, the outward closed ratio window, and the rational steering bounds. [56-of-58 proof](archive/sshx-r560-real-gap.Mix1LIfX/all-depth-frontier-invariant/proof.md) · [56-of-58 receipt](archive/sshx-r560-real-gap.Mix1LIfX/all-depth-frontier-invariant/frontier-receipt.json)

## Replay

Use Python 3.10 or later with assertions enabled, Git, and an experiments repository with commit `ee58c7288d659e0cab908bf3742f634d098b9837` and the listed blobs available locally. Set `package_dir` and `experiments_root` to the corresponding directories. The command can run from any directory.

```bash
set -o pipefail
frozen=archive/sshx-r561-freeze-and-structure.9wk3sANQ/two-residual-suffix-pairs
python3 -IBS "$package_dir/replay.py" --experiments-root "$experiments_root" |
    cmp - "$package_dir/$frozen/residual-receipt.json"
```

The adapter verifies all SHA-256 pins before executing the archived calculations. It reads the experiments blobs from the pinned Git object tree and uses the existing endpoint `tie-124/matched.py` for the interval dynamics and signed pullback. The original archive paths remain provenance keys in the exact receipts. Their inputs now come from the packaged archives and Git blobs. The adapter recomputes the 56-of-58 frontier and the residual pair result, requiring byte equality for both receipts. Crossing, localization, tail admission, transfer, curvature and steering retain their archived proof premises. [Input pins](inputs.json) · [Endpoint code at the experiments pin](https://github.com/the-omega-institute/trureturing-experiments/blob/ee58c7288d659e0cab908bf3742f634d098b9837/experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/tie-124/matched.py)
