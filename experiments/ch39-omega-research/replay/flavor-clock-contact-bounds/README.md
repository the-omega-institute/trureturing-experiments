# Flavor and arithmetic readouts on one spectral law

Versioned sources for three passages of Chapter 12 of *OMEGA Unification* and its four-spectrum appendix:

- [Three readings and one transition probability](three-reading-five-site.md). The five-site witness has scale $4031329.89373964104084\ldots$. The two open phase boxes have up-transition probabilities on opposite sides of the required escaping mean.
- [The height exclusion for two transition probabilities](height-exclusion.md). Neither phase progression produces an allowed positive ordinate up to $2^{23}$. One progression contains the reference ordinate, which fails the full selection windows.
- [The four-reading minimum](four-reading-minimum.md). On the fixed dictionary, matching the four ticks and the stationary derivative requires scale $41312660.323793619846036\ldots$ or above. At equality the discrete interpolation certificate gives the unique law.

All three use the fixed cut-9 selection windows and the RH input described in the notes. Their claims concern the shared spectral law in that model.

## Replay

Use Python 3.10 or later and `python-flint==0.9.0`. Start in this directory, inside a clone of the experiments repository. The programs use the model source from the [original fixed experiment revision](https://github.com/the-omega-institute/trureturing-experiments/tree/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay). Those files already belong to that revision, so the archive lists and reads them in place of supplying new copies.

```sh
archive_dir=$PWD
model_revision=ba0ac9539cdb641744054bf3a0398494f4cba1c8
model_prefix=experiments/ch39-omega-research/replay
replay_dir=$(mktemp -d)
export OMEGA_CLOCK_MODEL="$replay_dir/model"
mkdir "$OMEGA_CLOCK_MODEL"
while IFS= read -r model_file; do
  git show "$model_revision:$model_prefix/$model_file" > "$OMEGA_CLOCK_MODEL/$model_file" || exit
done < model-files.txt
cp scan-1674659450.json scan-6025362920.json "$replay_dir/"
cd "$replay_dir" || exit

python3 -B "$archive_dir/transition_witness.py"
python3 -B "$archive_dir/phase_progressions.py" 8388608 128
python3 -B "$archive_dir/progression_guard.py"
python3 -B "$archive_dir/scale-floors.py"

python3 -B "$archive_dir/verify_scan.py" scan-1674659450.json scan-6025362920.json
python3 -B "$archive_dir/discrete_four.py"
```

The two phase progressions check 74,332 and 74,334 points. The two JSON files are original contiguous contact-scan receipts. The scan verifier recomputes each block with the fixed selector and checks the accepted indices and interval overlaps. The two scans cover 54,784 indexed zeros. For a host with spare cores, pass `--workers N` to the scan verifier. The endpoint computation also runs on its own against the preserved receipts.

The shared interpolation code comes from the earlier [reference-ticks replay](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263056467), [two-reading replay](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263272531) and [three-reading replay](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263358097). The archived path to the pinned model is configurable through `OMEGA_CLOCK_MODEL`. The progression guard bisects 85 times because 120 steps at its lower precision could no longer determine the sign of a midpoint. Its assertions still require opposite endpoint signs, a bracket containing the root, a positive residue and positive weights.

To replay the extra up-transition exclusion in the four-reading note, run the following from the replay directory:

```sh
PYTHONPATH="$archive_dir" python3 -B -c '
import discrete_four as d
import mixed_separation as separation
d.model()
d.c.ex = d.cache_run(d.REPLAY / "ch39-physical-shared-scale.py")
d.certify(896, d.selected_sites(), separation.separation)
'
```
