# Figure-eight certificate over F₉

Run `trureturing-figure-eight-f9` to check the eight rows for the witness $t=i$, $s=1+i$ over $\mathbf F_3[i]/(i^2+1)$. For each selection of at most four rows the program looks for a nonzero square minor in the four columns. All selections of up to three rows are independent. Exactly the four-row selections AB and CD have vanishing determinant.

The three coordinate operations used in the determinant calculation are checked in Verus against arithmetic modulo three. Native tests exercise the complete matrix, a damaged input, and operations on all nine field elements. CI compares the command's output with the accompanying author program.

[Original certificate and manuscript](https://github.com/the-omega-institute/trureturing/pull/11517)

The [original finite-field programs](author/README.md) reproduce the figure-eight and bouquet certificates.
