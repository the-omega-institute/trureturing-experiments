# Finite level-eight refinement of the Designolle–Farkas Conjecture 10 refutation

Run the new standalone exact check from this experiment directory:

    python replay_selected_trace_level8.py

It performs exact rational elimination of only the endpoint pair/cubic contacts and sum-centrality equations through degree seven and proves that every selected moment through degree eight equals the required local trace value. No numerical SDP is required. Expected output is in selected-level8.log.

From the same experiment directory in the repository, reproduce the three preceding protected/core checks at their actual sibling locations (the main refutation experiment PR #4849 and tracial-selected predecessor PR #4843):

    python ../mub-conjecture10-refutation/replay_new_core.py
    python ../mub-tracial-selected-triple/verify_donor_contacts.py
    python ../mub-tracial-selected-triple/replay_tracial_obstruction.py

The main new-core replay SHA256 is f80c628a82b61a4d405c954519c85e657acd1dca1c43b3a38023a2155127c34d. The actual protected main-branch sibling scripts from #4843 have SHA256 ba96c599f985cbc03fe0adaaf66baba16763608a8c292a9ba63ad11364452b32 (donor-contact verifier, blob 76b72b82e2d1ab0f7df94d40bb75d9aa6aa9b056) and c8cd9edc322f343e127a8b17e1021518f9f19457b3c3b17fedf19a6aca476266 (negative-square replay, blob b12da77b5d45fb7aff58cd1498378b6a202f1964). The repository donor-contact verifier uses the existing sibling donor gzip, not a duplicated dataset.

The original exact protected donor is [trureturing-experiments/experiments/designolle-farkas-four-setting-three-outcome/certificate.json.gz](https://github.com/the-omega-institute/trureturing-experiments/blob/0bc0dead8f583880aa0bcfe565821b743c5c1c5c/experiments/designolle-farkas-four-setting-three-outcome/certificate.json.gz), gzip SHA cf00c849257103294b8b0223e7fa60d13a8bb5da529cf775ae0a22a7fa4ab5ee, raw SHA d54e935af75f4e69428fdcf695e57d486413cbb2f15a50819a5d7d077fdd913a. The original positive degree-three Gram certificate and its coefficient/positivity checks are credited, already-established protected dependencies. The source theorem unmodified by this refinement is the main Conjecture 10 refutation, exact source SHA d787a57725a2a88f5f6466be9972293bb593c4260c262534053af99959353716.

The finite level-eight argument is complete in FINITE_LEVEL_8_REFINEMENT.md, including the initial truncated null and degree accounting. It does not depend on the optional earlier level-24 refinement or any unmerged intermediate proof. The new and preceding replay scripts establish the exact arithmetic identities; the finite SDP duality, split Cauchy–Schwarz and density-interpolation arguments are written mathematics, not an end-to-end Lean/kernel claim. This is an explicit sufficient finite cutoff strengthening the same Conjecture 10 refutation, not another public-open KPI.
