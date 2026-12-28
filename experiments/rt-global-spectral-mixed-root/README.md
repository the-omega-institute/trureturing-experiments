# Global rank-weighted RT incidence root and mixed-rank PPT separation replays

These exact rational controls accompany the written global rank-weighted incidence spectral-root theorem and the connected mixed-rank example in the source-theories research volume [RT_GLOBAL_SPECTRAL_MIXED_RANK_INCIDENCE.md](https://github.com/the-omega-institute/trureturing-source-theories/blob/dev/docs/develop/theory/RT_GLOBAL_SPECTRAL_MIXED_RANK_INCIDENCE.md) ([source PR #1429](https://github.com/the-omega-institute/trureturing-source-theories/pull/1429)). The actual main-repository suppliers are [IncidenceRecoveryCone](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/Recovery/Projection/IncidenceRecoveryCone.lean), [DirectedThreeRoot](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/Recovery/Projection/DirectedThreeRoot.lean), and [PPTIncidenceDual](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/Recovery/Projection/PPTIncidenceDual.lean).

Run from the repository root with Python 3; no third-party packages are needed:

```sh
python3 experiments/rt-global-spectral-mixed-root/author_replay.py
python3 experiments/rt-global-spectral-mixed-root/independent_replay.py
```

The author replay uses exact `fractions.Fraction` arithmetic: 600 heterogeneous global profiles; 3,575 local and 600 global spectral inequalities; 600 exact spectral-root dual identities; 81,017 physical price and pair-product comparisons; and 2,923 exact PPT trace-reduction modifications. The cyclic connected overlapping family at sizes L=2 through 100 checks 15,147 sources and 10,098 shared rows. The literal interval checks use the exact root bracket [95686593881368,95686593881369]/10^14, strict directed floor comparisons, the Hessian and six radical witnesses, and the uniform PPT loss gap greater than 1/20,000,000. The independently implemented replay checks the literal inequalities by a separate rational interval calculation.

These finite controls corroborate, not replace, the universal written proofs. The family has reference dimension two, branching (1,2,3), two shared rows per source and private singleton counts (1,0,2). The result is an exact global effective incidence optimizer and strict PPT-surrogate separation for this unbounded connected family; the arbitrary heterogeneous global spectral expression is a lower bound with a root-attainment criterion, not a claimed closed form above every unattained root. The arbitrary physical joint CPTP correspondence is an inherited written supplier. Main-repository formal admission and source coverage are tracked separately; this archive contains only independent/author experimental controls.
