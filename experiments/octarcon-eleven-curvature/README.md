# Curvature at odd part eleven

The marked regular Klein bottle covers in §30.8 of *Geometric Intuition for Quantum Computing* have a sharp curvature floor at every degree $11\cdot2^k$ with $k\ge20$. The proof uses three periodic signed affine constructions and a fourth construction at exponent 29. This program checks their finite arithmetic with Python 3 and the standard library. [All-exponent proof](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7435438913) · [Sharp obstruction at exponents 18 and 19](https://github.com/the-omega-institute/trureturing-books/issues/7351#issuecomment-7435283981)

From the repository root run

```sh
python3 experiments/octarcon-eleven-curvature/verify.py
```

For each block, the program composes eleven integral affine reflections. Polynomial reduction in the binary field of order 1024 gives the three nonzero minors 1019, 544 and 36. At exponent 29, two signed blocks have the same ten-dimensional component. The program retains the parities of their next translation layers and the trace in the order-32 center. It uses the carry when adding a pair of odd translations and closes the row subgroup under squares. The translation subgroup has order $2^{17}$, giving order $11\cdot2^{27}$ before the cyclic central product and $11\cdot2^{29}$ afterwards. The final ordinary interval contains eleven integers, and each successive interval starts eleven integers later. The infinite lattice and optimality arguments are in the linked proofs.
