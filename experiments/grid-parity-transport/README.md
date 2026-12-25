# Rectangular-grid parity and port transport

From this directory, install the released program with [mise](https://mise.jdx.dev) and run it:

```sh
mise trust mise.toml
mise exec http:trureturing-grid-parity-transport -- trureturing-grid-parity-transport --output parity-transport-verification.json
```

`mise.toml` pins the release and its SHA-256 for macOS arm64, Linux x86-64 and Linux arm64.

Run `trureturing-grid-parity-transport` to reproduce the finite regression experiment from the rectangular-grid manuscript. The four progress lines give the grid dimensions and the number of feasible pairs. The command then prints the full JSON result and writes it to `parity-transport-verification.json`. Use `--output PATH` to choose a destination.

The experiment enumerates the incidence ranks of all labelled graphs on one to five vertices, the action of S4 on the three pairings, lattice-step signatures through length seven, four finite rectangular grids and sharp paths of lengths two through sixty. The reported 4×6 example records the overloaded component and its compensating capacity. Pairing selection follows the original integer-seeded MT19937 sequence. The result's `script_sha256` identifies the author's Python source used to define the experiment.

Every completed routing calls `policy::balanced`. Verus checks both signed terminal partitions and their implication for twice the edge defect, for all representable inputs. The grid enumeration, path tracing, JSON serialization and filesystem are outside that proof. Continuous integration reruns both programs on each supported platform and compares complete output bytes, report bytes and success and rejection codes. The manuscript supplies the universal mathematical claims.

[Author program](https://github.com/the-omega-institute/trureturing/blob/2d620435430f4444815e51967161fd30e740c76b/tools/scripts/agent/grid-parity-transport/verify_parity_transport.py) · [Published experiment](https://github.com/the-omega-institute/trureturing-experiments/blob/d96621ce210b8853b202a287ecb538bd7a6ae273/experiments/theory/grid-parity-transport/verification.json) · [Manuscript](https://github.com/the-omega-institute/trureturing-source-theories/blob/bf6d41f583889da67143cf9bb2469296ed6d7234/docs/develop/theory/RECTANGULAR_GRID_PARITY_TRANSPORT.md)

Run `python3 author/verify_parity_transport.py --output verification.json` in this directory to regenerate the paper's finite report. [Published report](../theory/grid-parity-transport/verification.json)
