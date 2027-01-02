# Reproduce the four-setting three-outcome hierarchy refutation

The new exact symbolic core is in `replay_new_core.py`. Run it from this directory with Python and SymPy. The other two checks are the already protected scripts in the sibling `mub-tracial-selected-triple` directory, added in PR #4843, rather than duplicating them. From the experiments repository root:

```sh
python experiments/mub-conjecture10-refutation/replay_new_core.py
python experiments/mub-tracial-selected-triple/verify_donor_contacts.py
python experiments/mub-tracial-selected-triple/replay_tracial_obstruction.py
```

The donor verification reuses the original protected `designolle-farkas-four-setting-three-outcome/certificate.json.gz` (compressed SHA256 cf00c849257103294b8b0223e7fa60d13a8bb5da529cf775ae0a22a7fa4ab5ee; raw SHA256 d54e935af75f4e69428fdcf695e57d486413cbb2f15a50819a5d7d077fdd913a), as delivered by #4674. The two independent reviewers and root ran the original 9-file proof manifest with all three scripts. The exact new symbolic replay SHA256 is f80c628a82b61a4d405c954519c85e657acd1dca1c43b3a38023a2155127c34d. The earlier pointed-tracial replay SHA256 is c8cd9edc322f343e127a8b17e1021518f9f19457b3c3b17fedf19a6aca476266 and the repository-relative donor script differs from its original only in the protected donor path. The finite linear certificate outputs rank 63 of 71 slots and squared norm −18. The prior protected coefficient identities and positive Gram certificate were independently rechecked (77/804 Gram orbits, 2001/2834 words, 147 positive pivots).

These are exact checks supporting the written hierarchy-only theorem, including the analytic centralizer, propagation, chiral decomposition and compactness proof. They do not constitute end-to-end Lean proof, an explicit numerical gap, or a claim about classical MUB6.
