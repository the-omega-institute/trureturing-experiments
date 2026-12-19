# Source evidence

The degree-54 and degree-55 inputs are byte-identical to the launched [experiment archive](https://github.com/the-omega-institute/trureturing-experiments/tree/e2c6117fc4cb528a33380d573eaa06a2c8910d89/experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase). The table gives the original degree-56 source paths. The two model summaries retain the fields used by the replay.

| Local path under `degree56` | Original path |
| --- | --- |
| `inputs/positive.json` | `c56-positive/certificate.json` |
| `inputs/positive-model.json` | `c56-positive/runner-result.ready.json` |
| `inputs/positive-proof.md` | `c56-positive/PROOF.md` |
| `inputs/bank22-proof.md` | `c56-positive/inputs/r652/PROOF.md` |
| `inputs/uniform.json` | `c56-uniform/certificate.json` |
| `inputs/uniform-model.json` | `c56-uniform/result.ready.json` |
| `inputs/uniform-proof.md` | `c56-uniform/PROOF.md` |
| `inputs/split.json` | `c56-uniform/inputs/candidate/exact-c56.json`, also at `c56-positive/inputs/r653/exact-c56.json` |
| `inputs/split-proof.md` | `c56-uniform/inputs/candidate/PROOF.md` |
| `native_gates.py` | `c56-uniform/native_gates.py` |

The positive and uniform source manifests have SHA-256 `ac16c65eba037a5ed28f816d96f11ba3f1bcb39a684d2be6e685f6ddb123d5c3` and `c1bb23c2c6c71b2482b6bcc2c30f5cf1f40ea1cdd284388dd224c5a52b152ddb`, respectively. The original verifiers each regenerated their certificate byte for byte. The split JSON snapshots also match byte for byte. The portable C54 gate table, interval arithmetic, shared exact arithmetic, positive phase code and bank 19 input match the corresponding files in the original C56 packets.

The portable selector and positive checker are adapted from `c56-positive/select_c56.py` and `c56-positive/verify_c56_positive.py`. Their paths point to the sibling portable inputs. The unit-trace chart in `trace_chart.py` uses the dyadic branch of `c56-positive/inputs/r652/derive_c55.py` for the stationary and matched-mass calculations. [Replay inventory](../SHA256SUMS)
