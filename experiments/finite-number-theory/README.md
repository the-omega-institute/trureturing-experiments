# Finite number theory experiments

These seven programs reproduce bounded computations from the original research pull requests. Run the commands below in this directory with Python 3.12. The Erdős 458 and two Wang programs use SymPy 1.14.0.

The commands shown were checked with Python 3.12.13. Compare both standard output and standard error. Wang’s H₆ program includes elapsed seconds in its output, which vary by machine.

| Source and original investigation | Reproduction commands |
| --- | --- |
| [erdos458-lcm-gap-check.py](https://github.com/the-omega-institute/trureturing/pull/8257) | `python erdos458-lcm-gap-check.py 20000000` |
| [erdos677.py](https://github.com/the-omega-institute/trureturing/pull/8768) | `python erdos677.py 40000 24` |
| [erdos850.py](https://github.com/the-omega-institute/trureturing/pull/8692) | `python erdos850.py --limit 2000 --steps 2`<br>`python erdos850.py --limit 200000 --steps 3` |
| [erdos985.py](https://github.com/the-omega-institute/trureturing/pull/8774) | `python erdos985.py 200000`<br>`python erdos985.py 2000000`<br>`python erdos985.py 20000000` |
| [rotondo-lucas-carmichael-check.py](https://github.com/the-omega-institute/trureturing/pull/8382) | `python rotondo-lucas-carmichael-check.py 200000` |
| [wang-h6-port-filling.py](https://github.com/the-omega-institute/trureturing/pull/8949) | `python wang-h6-port-filling.py` |
| [wang-port-low-layers.py](https://github.com/the-omega-institute/trureturing/pull/8958) | `python wang-port-low-layers.py` |

The Wang H₆ command above uses the default four-branch table comparison. The low-layer command reproduces layers 2–4. The complete single-branch H₆ factorization has a separate, longer runtime.

The source snapshot preserves the file modes and bytes of the Tools release used by the downstream checkout. [Tools source](https://github.com/the-omega-institute/trureturing-tools/tree/9a1740e55c7f8d0419d8049aea47a6e05488db38/tools/scripts/agent/openproblem) · [Recorded author and release comparisons](https://github.com/the-omega-institute/trureturing/issues/36447#issuecomment-7619757498)

[Original programs, reproduction commands and references](author/README.md)
