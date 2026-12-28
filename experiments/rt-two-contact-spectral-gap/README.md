# RT two-contact mixed-rank optimum and single-spectral dual gap

These exact rational controls accompany the independent source manuscript `RT_TWO_CONTACT_SINGLE_SPECTRAL_GAP.md` and its exact predecessor [source-theories #1429](https://github.com/the-omega-institute/trureturing-source-theories/pull/1429) ([merged source volume](https://github.com/the-omega-institute/trureturing-source-theories/blob/4e4c714cdade7f60c1421038c6395d02f52fe7d9/docs/develop/theory/RT_GLOBAL_SPECTRAL_MIXED_RANK_INCIDENCE.md)). Actual main-repository suppliers include [IncidenceRecoveryCone](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/Recovery/Projection/IncidenceRecoveryCone.lean) and [PPTIncidenceDual](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S3/Quantum/Recovery/Projection/PPTIncidenceDual.lean).

Run from the repository root under Python 3. No third-party packages are required.

```sh
python3 experiments/rt-two-contact-spectral-gap/author_replay.py
python3 experiments/rt-two-contact-spectral-gap/independent_replay.py
```

The author replay checks the exact rational loss `3002501000000/3008008004001`, cap vector, rational rank-two completely positive factorization, route-price identities and all constants in the uniform single-product dual margin. It exercises 13,969 normalized rational-amplitude product test pairs (including every four-point amplitude-grid support pattern), 1,000 generic symmetric-gauge contact identities, and 10,098 overlapping shared rows / 15,147 sources in the cyclic family. The independently implemented reviewer replay verifies the exact factorization, all physical route price inequalities, dual energy, quantitative gap constants, 3,000 product controls, 13 connected graphs and 156 one-atom-per-row law controls. Both use exact fractions, not floating-point optimization.

These finite controls corroborate rather than replace the universal proof. The literal effective row has reference two, branching (2,1,3), rank (2,1,2), and rational residual source caps strictly below 1/20. The exact optimum requires two tight product contacts, and every single product certificate lies strictly below it by more than 1/10^10. The connected extension uses rational caps twice those values, not a claim that private unit singleton commitments produce all-unit original source budgets. Underlying arbitrary joint CPTP incidence correspondence is an inherited written supplier. Main repository native proof/admission is maintained separately.
