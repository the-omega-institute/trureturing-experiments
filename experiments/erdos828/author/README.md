# Erdős 828 totient experiments

Run the commands from this directory. The factor and radical programs use SymPy. The three recorded source versions reproduce the 30-million scan and the complete default factor-count run. For radical reduction, 47,052 solutions with n ≤ 200,000 and the seven-member squarefree chain were reproduced. The full default command also runs deeper searches.

| Reproduction command | Original investigation |
| --- | --- |
| `python3 erdos828.py 30000000` | [Source](https://github.com/the-omega-institute/trureturing/pull/8863) |
| `python3 erdos828-factor-count.py` | [Source](https://github.com/the-omega-institute/trureturing/pull/8895) |
| `python3 erdos828-radical-reduction.py` | [Source](https://github.com/the-omega-institute/trureturing/pull/8869) |
