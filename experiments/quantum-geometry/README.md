# Quantum geometry replay programs

These programs accompany the book [Geometric Intuition for Quantum Computing](https://github.com/the-omega-institute/trureturing-books). Use the experiment commit cited in the chapter and run its commands from this repository root. The replay directory contains the numerical certificates for the octant geometry, quaternion fits, Tribonacci estimates, and finite Robin address tests.

Most programs use the Python standard library. The certificates that import `flint` use python-flint, and the JavaScript variance certificate runs with Node.js. Keep adjacent programs and data together when reproducing a result.

For example, the chapter on the critical line gives the deterministic two-frame test at input 5042:

```sh
python3 experiments/quantum-geometry/replay/robin-two-frame-test.py 5042
```

The specified input chooses frame 4 and the absolute margin increases. See the book for each certificate's hypotheses, input and expected bounds.
