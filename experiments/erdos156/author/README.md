# Erdős 156 and finite Sidon sets

Run the commands from this directory. The growth and second-moment programs read the 10,000-line [OEIS A005282 b-file](https://oeis.org/A005282/b005282.txt). Save it as `b005282.txt`. The recorded SHA-256 is `f544737c5d113db2e927916286859be29e2fec76102b9eb66cde9d2dc6a0ef2f`. The coset experiment uses NumPy 2.0.2.

| Reproduction command | Original investigation |
| --- | --- |
| `python3 erdos156-greedy-growth.py b005282.txt` | [Source](https://github.com/the-omega-institute/trureturing/pull/8796) |
| `python3 erdos156-second-moment.py b005282.txt 200` | [Source](https://github.com/the-omega-institute/trureturing/pull/8802) |
| `python3 erdos156-covering-threshold.py` | [Source](https://github.com/the-omega-institute/trureturing/pull/8815) |
| `python3 erdos156-representative-freedom.py 24` | [Source](https://github.com/the-omega-institute/trureturing/pull/8824) |
| `python3 erdos156-coset-coverage.py 24` | [Source](https://github.com/the-omega-institute/trureturing/pull/8820) |
