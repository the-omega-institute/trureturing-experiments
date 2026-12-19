# Folded cap-1293 inner verifier

Under the registered three-release mask and the disagreement premises in [PROOF.md](PROOF.md), a controller with the full 77-slot R261 forward profile and at least eight required depth-seven reverse cylinders has charged miss above \(1/100\) whenever charged size is at most \(1/100\). At eight cylinders the miss floor is approximately \(0.010000078345137\). The checker also accepts mixed-depth reverse certificates and the two forward container formats from R263.

## Run

Use Python 3.11 from this directory. First run the [accepted multiple-cylinder regeneration](../folded-singlet-cap1293-multiple-cylinders.md#regeneration) in a scratch directory. Retain its generated dispatch and support tables and both output JSON files in one directory. Run the [accepted prefix-free parent checker](../folded-singlet-cap1293-prefix-free-parents.md#replay) on the same inputs, and place its output there as well. Set `captures` to the absolute path of that directory.

~~~sh
set -euo pipefail
python3 -IB checker.py cases.json --capture-dir "$captures" | cmp - exact.json
python3 -EB verify.py --capture-dir "$captures" | cmp - verification.json
~~~

The capture directory contains `dispatch-risk.tsv`, `repair-support.tsv`, `single-cylinder.json`, `folded-multiple-cylinders.json`, and `folded-prefix-free-parents.json`. The verifier checks their digests and reruns the three accepted Python checkers. It uses the existing registration, row model, and packed grid at their repository paths. The case file may reside anywhere.

## Supply a certificate

Pass a JSON object mapping case names to objects with `forward`, `reverse`, and an optional integer `proxy_paid_records`. Words denote cylinders on the common 1291-record suffix after `72` or `83`.

| Field | Meaning |
| --- | --- |
| `forward` | `{"kind":"cylinders","words":[...]}` specifies a fixed prefix-free container over digits 0–8. `{"kind":"parent_caps","parents":[...]}` specifies prefix-free parents with `word`, `extra_records`, and `cap`. `{"kind":"r261_pooled","optional_cap":77}` uses the registered profile with a pooled cap from 0 through 77. |
| `reverse` | A list of distinct, nonempty, prefix-free words over 7 and 8. Every listed cylinder must lie wholly in the reverse disagreement. The empty list contributes zero required mass. |
| `proxy_paid_records` | A single fixed replacement length for all required cylinders. It defaults to 1291 minus the longest required word. The length and the longest word must fit after the two paid anchor records. |

The experimenter supplies forward containment and mandatory reverse membership for the policy or class under study. The report uses exact rational strings. `strictly_excluded: true` certifies that the charged miss lower bound at charged size at most \(1/100\) is strictly above \(1/100\). A false flag leaves feasibility open.

| Full-profile reverse premise | Charged miss floor, rounded | Strict exclusion |
| --- | ---: | --- |
| Six depth-seven cylinders | 0.009999520120449 | No |
| Seven depth-seven cylinders | 0.009999799232793 | No |
| Eight depth-seven cylinders | 0.010000078345137 | Yes |
| Twelve depth-seven cylinders | 0.010001194794512 | Yes |
| `777777` and `8888888` | 0.009999675182862 | No |
| `777777`, `8888877`, `8888887`, and `8888888` | 0.010000233407550 | Yes |

## Source identity

The local source SHA is `ddf00182ce718611afbaed7cd08c7917bd2278df` in `the-omega-institute/trureturing-experiments`. Its tree is `7137b2a75378bf37413b33e172fc1ac9c88c4ef2` and the accepted #3447 head is `5f2b61acd71badb8f7e15eb39b89ae83e1bb4c8c`. [Source manifest](SOURCES.json)

The manifest records the accepted repository paths, Git blob IDs, SHA-256 digests, and the commits used for source comparisons. Generated captures are checked against the digests declared by the accepted checkers. [Accepted checker](../folded-singlet-cap1293-prefix-free-parents.py) · [Accepted derivation](../folded-singlet-cap1293-prefix-free-parents.md)

The verification report reproduces all three accepted output files byte for byte, the 78 forward capacities, both 129-entry cutoff tables, including the corrected unequal-weight cutoff, the three R262 witnesses, and 60 exact shallow-score comparisons. The weighted credit uses the two different signal weights in the accepted fold. The verification checks the corrected cutoff against an independent exact computation. The proof applies to the registered cap, release mask, and retained floors. Unrestricted cap-1293 feasibility and Chapter 39 native instrument and calibration obligations remain open. [Exact cases](exact.json) · [Verification report](verification.json)
