# Kneser triangle Ramsey certificates

Run the commands from this directory. Install python-sat 1.9.dev27 and set `DRAT_TRIM` to the executable from [drat-trim](https://github.com/marijnheule/drat-trim/tree/2e3b2dc0ecf938addbd779d42877b6ed69d9a985). Keep these files together. The embedding program imports definitions from its sibling certificate file.

| Reproduction command | Original investigation |
| --- | --- |
| `python3 kneser-95-reduction.py` | [Source](https://github.com/the-omega-institute/trureturing/pull/11040) |
| `python3 kneser-certificates.py --drat-trim "$DRAT_TRIM"` | [Source](https://github.com/the-omega-institute/trureturing/pull/11040) |
| `python3 kneser-embeddings.py` | [Source](https://github.com/the-omega-institute/trureturing/pull/11040) |
| `python3 kneser-sharpness.py` | [Source](https://github.com/the-omega-institute/trureturing/pull/11040) |
