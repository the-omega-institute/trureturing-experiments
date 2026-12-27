# Notes behind Appendix N

Appendix N of *Geometric Intuition for Quantum Computing* contains two remarks with explicit error budgets and numerical benchmarks: the Mellin–Plancherel solver for the Nyman–Beurling Gram matrix and the joint budget of unit-support Burnol packets. Each note states what it supports, gives the written proof where there is one and lists what its program checks. None of this is a Lean verification.

| Note | Programs | Supports | Checks |
| --- | --- | --- | ---: |
| [The uniform constant of the panel quadrature](gauss-legendre-constant.md) | [gauss-legendre-constant.py](gauss-legendre-constant.py) | $C_1=5.86\times10^8$, in fact $C_1<6.19\times10^7$ | 14 |
| [A fixed-point schedule for the Chebyshev solve](fixed-point-schedule.md) | [fixed-point-schedule.py](fixed-point-schedule.py) | $D_{\mathrm{op}}$, $\Gamma_{\mathrm{op}}$, $B$ and the error statements (i)–(iii) | 100 |
| [Euler–Maclaurin at low height](euler-maclaurin-remainder.md) | [euler-maclaurin-remainder.py](euler-maclaurin-remainder.py) | $N_{\mathrm{EM}}=\lceil2(\lvert t\rvert+B_\zeta)\rceil$, $K_{\mathrm{EM}}=\lceil B_\zeta\rceil$ for all real $t$ | 143 |
| [Replay of the quadrature benchmark](gram-quadrature-benchmark.md) | [gram-quadrature-benchmark.py](gram-quadrature-benchmark.py) | the well-conditioned rows of the benchmark and the comparison at $N=128$ | 43 |
| [Replay of the unit-support Burnol packet budgets](burnol-packet-replay.md) | [burnol-packet-replay.py](burnol-packet-replay.py), [burnol-packet-tables.py](burnol-packet-tables.py) | the infima of item 1, Tables 1 and 2 and the window statements beside them | 312 |

All programs need python-flint 0.9.0; `gram-quadrature-benchmark.py` also needs NumPy. Each checking program stops with a nonzero exit status at the first failed check and otherwise ends with `PASS <number> checks`. The longest run, `gram-quadrature-benchmark.py`, takes about a minute.

~~~sh
cd experiments/quantum-geometry/appendix-n-notes
for f in gauss-legendre-constant fixed-point-schedule euler-maclaurin-remainder \
         gram-quadrature-benchmark burnol-packet-tables; do
  python -B "$f.py" | tail -n 1
done
~~~
