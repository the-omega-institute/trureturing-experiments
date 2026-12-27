# Three traces read the bridge defect

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the paragraph ending the three-trace experiment: different defects differ at a minimum of $47$ addresses, the closure collides with $H'\approx0.0565182$ at one responsive address for the first setting, the sharp limit of $23$ whole-address replacements per fit, and $7$ replacements with a single shift.

Program: [`three-trace-bridge.py`](three-trace-bridge.py).

## Inputs and model

Three ordinates are certified in intervals of radius $3\cdot10^{-9}$ about $40.918719012$, $52.970321478$, $65.112544048$ by sign changes of the completed zeta function on the critical line (Euler-transformed eta series with an explicit tail bound, in interval arithmetic); the classical Riemann hypothesis (frozen theorem `D5/S3/Zeros/GRH.riemannHypothesis`) places the zeros on the line. The spins are $q_1,q_2$ as in the previous notes, the defect changes the second spin to $q_2[(57+iH)/(57-iH)]^2$, and at each labelled address three squared readings are taken at $s=q_1$, $q_1e^{i\beta/2}$ and the defective $q_2$, with $1/2\le\cot\beta\le1$. Each fit has one origin, and each trace its own signed gain and offset; the report keeps labels and the Pearson matrices of the three-entry traces.

## Derivation

1. **Families.** With $L_0=2l$, $R_0=2r$, $a=L_0\cdot R_0$, $b=(L_0i)\cdot R_0$, the aperture is $(a\cos\omega+b\sin\omega)/4$. Enumeration gives $16$ zero pairs (dark), $16$ with one coordinate of magnitude $4$ (axial) and $32$ with both of magnitude $2$ (diagonal).
2. **Covariance.** The two sampling columns are the centred $\cos(\gamma\log2)$ and $-\sin(\gamma\log2)$ over the three ordinates. Their covariance has eigenvalues $0<L<M$ certified as $0.48869758<L<0.48869767$ and $0.51117337<M<0.51117347$. In principal coordinates put $K=\sqrt{LM}$, $q(t)=u^TCu/K$, $b(t)=u^TCJu/K$; then $\cot\theta_\delta(t)=q(t)\cot\delta+b(t)$ for the output angle of an input turn $\delta\ne0$, and the map $t\mapsto\theta$ is strictly increasing.
3. **Rigidity.** Two fits with different defects can agree at an address of a family for at most one shift ($(q-q')\cot\beta+b-b'=0$ has at most one solution). If they agree at an address in each family, the identities $q(t+\pi/2)=(M+L)/K-q(t)$, $b(t+\pi/2)=-b(t)$ give $(M+L)\cot\Delta/K$ in each fit, so the defects are equal. Hence different defects differ at at least $48-m$ responsive addresses, where $m$ is the largest multiplicity of a shift in one family; the $16$ dark addresses always agree.
4. **Attainment.** Put $A=2\arctan(19/180)$ and $\Delta=8\arctan(H/57)-A$, the input turn from the first trace to the defective one, so $\Delta=-A$ at closure. Let $t=0$ be the principal axis of the eigenvalue $M$, so $Kq(t)=M\cos^2t+L\sin^2t$ and $Kb(t)=-(M-L)\sin t\cos t$. Take the closed fit at $t=0$ and the other at $t'=-\beta$. The calibration angles agree, because $K[q(-\beta)\cot\beta+b(-\beta)]=(M\cos^2\beta+L\sin^2\beta)\cot\beta+(M-L)\sin\beta\cos\beta=M\cot\beta=Kq(0)\cot\beta$. With $T=\tan(-A)$ and $T'=\tan\Delta'$, equality of the defect angles is $M/T=(M\cos^2\beta+L\sin^2\beta)/T'+(M-L)\sin\beta\cos\beta$, that is,
   $$T'=\frac{T(M\cos^2\beta+L\sin^2\beta)}{M-T(M-L)\sin\beta\cos\beta},\qquad H'=57\tan\frac{\arctan T'+A}{8}.$$
   Since $T<0$ and $0<L<M$, the factor of $T$ lies in $(0,1)$, so $T<T'<0$ and $H'>0$. The program checks this formula against the directly computed collision at all $32$ settings; at the first diagonal setting this is the closure versus $H'=0.0565182\ldots$ (the last setting gives $0.0386744\ldots$).
5. **Menus.** The program computes, for menus of $1,2,3,4,8,16,31,32$ settings, the exact report distance and the replacement cutoff $\lfloor(d-1)/2\rfloor$: $(1,16,7)$, $(2,32,15)$, $(3,37,18)$, $(4,40,19)$, $(8,44,21)$, $(16,46,22)$, $(31,46,22)$, $(32,47,23)$. With $32$ settings the distance is $47$, so $23$ replacements per fit are tolerated and $24$ against $23$ give a common report; a single shift allows $7$.

The program also checks the bridge cochain identities and evaluates the constants of the book's noise bound.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/three-trace-bridge.py
```

Needs mpmath (1.3.0 was used); about three seconds. Last line `PASS 169 checks`.

First posted as a discussion comment on the book repository.
