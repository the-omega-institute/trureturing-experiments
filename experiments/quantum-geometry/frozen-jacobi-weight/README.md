# A doubled Fourier mode detects the frozen material Jacobi defect

Take the marked circle chart \(Z(x)=x+\pi(x)\), with smooth periodic \(\pi\), positive coframe \(\rho=1+\pi'\), and normalized circle integral \(\langle\cdot\rangle\). Then \(\langle\rho\rangle=1\). Set \(A(f)=\langle\rho f\rangle\) and \(\widehat f=f-A(f)\). The calculation only needs a smooth positive weight of integral one, so it applies to every coframe in this chart.

For \(z=e^{ix}\) work first on complex Laurent polynomials with \(D(z^k)=kz^k\). The physical spatial derivative is \(\partial_x=iD\). Define \([f,g]=fDg-gDf\), \(B_A(f,g)=[\widehat f,\widehat g]\), and let \(J_A\) be the left-nested cyclic sum of \(B_A\). The ordinary vector-field bracket obeys Jacobi. Since \(D\widehat h=Dh\), the first nested term is
\[
B_A(B_A(f,g),h)=[[\widehat f,\widehat g],\widehat h]-A(B_A(f,g))Dh.
\]
The three ordinary terms sum to zero, leaving
\[
J_A(f,g,h)=-\sum_{\mathrm{cyc}} A(B_A(f,g))Dh.
\]

Let \(f=z^n,\ g=z^{-n},\ h=z^{2n}\) for any integer \(n\ne0\). Write \(a=A(f)\), \(b=A(g)\), \(c=A(h)\), and \(d=A(z^{3n})\). In cyclic order the three inner means are \(2n(ab-1)\), \(3n(a-bc)\), and \(n(ac-d)\). Only \(Dh\) contributes at frequency \(2n\). Thus
\[
[z^{2n}]J_A(z^n,z^{-n},z^{2n})=4n^2\bigl(1-A(z^n)A(z^{-n})\bigr).
\]
For real \(\rho\) the two moments are conjugate. If \(\eta=\min_x\rho(x)>0\), then \(\langle z^n\rangle=0\) gives
\[
|A(z^n)|=|\langle(\rho-\eta)z^n\rangle|\le1-\eta<1.
\]
The doubled coefficient is therefore strictly positive for the \(D\) convention even at constant coframe. It survives projection modulo constants.

The physical real bracket has an explicit witness. Use \(f=\cos nx,\ g=\sin nx,\ h=\cos 2nx\) and \(\partial_x\) in place of \(D\). For \(u=A(f)\) and \(v=A(g)\), the first inner bracket is \(n(1-u\cos nx-v\sin nx)\). Its mean is \(n(1-u^2-v^2)\). The other cyclic terms after ordinary Jacobi cancellation contribute only at frequency \(n\). The coefficient of \(\sin 2nx\) in the physical Jacobiator is \(2n^2(1-u^2-v^2)>0\). One must apply the physical derivative twice in the nested complex calculation, which reverses the overall sign of its \(D\)-convention coefficient.

This refutes a Lie bracket obtained by holding the material mean fixed while iterating brackets. In the canonical marked phase space the mean varies with \(Z\) under the compensated generators. Its variation cancels the frozen defect in the classical Dirac bracket after removal of the mean translation row. The nonlinear quantum realization of the remaining constraints is open. [Canonical bracket and its exact fixture](https://github.com/the-omega-institute/trureturing-experiments/pull/1999)

## Exact replay

Run from this directory.

    python3 ch39-frozen-jacobi-weight.py

The script computes the nested brackets by multiplying finite Laurent series with exact Gaussian rational coefficients. It tests both signs of \(n\) with the constant coframe, even perturbations, and perturbations with sine and higher harmonics. Each test uses the coefficient triangle bound to certify a strictly positive coframe and checks the real witness with the physical derivative. [Experiment issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2001) · [Lean formalization issue](https://github.com/the-omega-institute/trureturing/issues/41579)
