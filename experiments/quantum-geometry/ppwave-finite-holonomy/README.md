# Finite marked holonomy does not identify sandwich-wave scattering

Any deterministic procedure that terminates on the flat transcript after finitely many marked parallel transports around prescribed coordinate loops gives the same transcript on some nonflat smooth vacuum sandwich wave. An initially comoving probe has zero outgoing transverse velocity in the flat witness and strictly negative outgoing velocity along its initial screen direction in the nonflat witness.

## Prescribed paths and marked observations

Fix an incoming and outgoing Brinkmann screen and a coordinate window $[0,T]$ containing the support of the wave. Use
$$
ds^2=2\,du\,dv+dX^\mathsf{T}dX+X^\mathsf{T}K(u)X\,du^2,
\qquad K(u)=\lambda f(u)D,\qquad D=\operatorname{diag}(1,-1).
$$
Symmetry and trace zero give $R_{uu}=-\operatorname{tr}K=0$. An observed path is a piecewise $C^1$ closed coordinate curve $\gamma=(u(s),v(s),X(s))$ with a supplied base point and frame. The recorded observation can be the full linear holonomy. Choices may use all earlier such observations and the fixed coordinate data, including an adaptive stopping rule. The same model permits base points inside the wave window.

In the null frame $E_+=\partial_u-\tfrac12(X^\mathsf{T}K X)\partial_v$, $E_-=\partial_v$, $E_i=\partial_{X_i}$, the only frame derivatives along a path are $\nabla E_+=-(KX)_iE_i\,du$ and $\nabla E_i=(KX)_iE_-\,du$, with a sum over the screen index in the first formula. For components $(a,b,c)$ in $(E_+,E_i,E_-)$, the parallel equations give $a'=0$, $db=aKX\,du$, and $dc=-b\cdot KX\,du$. Integration along a closed loop gives the null rotation
$$
(a,b,c)\ \longmapsto\ (a,b+az,c-z\cdot b-\tfrac12a|z|^2),
\qquad z=\lambda\oint_\gamma f(u) D X\,du.
$$
For example, the cross legs of a rectangle at fixed $u$ contribute zero. Its constant-screen legs give the screen-offset difference multiplied by the integral of $K$ over its subwindow.

## A smooth profile with the flat transcript

Run the procedure on the flat profile and record its finite list of paths and base-point times. Each component of each $z/\lambda$ is a homogeneous linear functional of $f$. Add the homogeneous condition $\int_0^T f(u)\,du=0$. Choose an open interval strictly inside $(0,T)$ disjoint from the finitely many base-point times. If there are $r$ scalar constraints, take $r+1$ nonzero smooth bumps supported on disjoint subintervals there. The linear map on their span has a nonzero kernel. Any nonzero combination from that kernel is an admissible $f\in C_c^\infty((0,T))$. At each marked base point the metric agrees with flat space in a neighborhood. The marks can therefore be represented by the same frames in both profiles.

Multiplying $f$ by a positive $\lambda$ keeps every recorded null rotation equal to the identity. The first query is the same in both witnesses. With equal responses through any query, determinism selects the same next path or the same stopping decision. This gives equality of the entire finite flat transcript even when its length was selected adaptively.

For an initially comoving unit separation along the first screen axis, the exact transverse geodesic equation is $x''=\lambda f x$ with $x(0)=1$ and $x'(0)=0$. A central geodesic at $X=0$ provides the reference. Both probes can be timelike with $du/d\tau=1$ by setting $dv/d\tau$ using the timelike normalization. Put $C=T\|f\|_1$. The Volterra operator $(Vx)(u)=\int_0^u(u-s)f(s)x(s)\,ds$ has sup norm at most $C$. If $0<\lambda C<1/2$, then $x=1+\lambda Vx$ and
$$
\|x-1\|_\infty\le\frac{\lambda C}{1-\lambda C}<1.
$$
Hence $x>0$ on the window, and $q=x'/x$ satisfies $q'=\lambda f-q^2$ and $q(0)=0$. The zero mean gives
$$
q(T)=-\int_0^T q^2\,du<0.
$$
Equality would force $q=0$ everywhere and then $f=0$. Since $x(T)>0$, the velocity $x'(T)$ is strictly negative. The outgoing region is flat, so this velocity is constant there. In the other witness $x(u)=1$ throughout. The nonflat witness has nonzero curvature wherever $f$ is nonzero.

## A rational replay

Run with the Python standard library from the repository root.

```sh
python3 experiments/quantum-geometry/ppwave-finite-holonomy/ch39-ppwave-finite-holonomy.py
```

Use $T=5$ and put a copy of $b'''(t)$, for $b(t)=t^6(1-t)^6$, on each of $u=1+t$ and $u=3+t$ for $0\le t\le1$. Set $f=0$ elsewhere. This replay profile is $C^2$ because $b'''$ and its first two derivatives vanish at each endpoint. Each copy annihilates polynomial weights of degree at most two by integration by parts. Both rectangles on $[0,5/2]$ and $[5/2,5]$ meet one copy and give identity holonomy at any constant screen offsets. A loop on $[0,5]$ along $X=(u,u^2)$ and returning along $X=0$ also gives the identity. Its path is completed by connectors at fixed $u$. For the marks at $0$ or $5/2$, $f$ vanishes near the base time.

The program computes a rational upper bound $L$ for $\|f\|_1$ by integrating the absolute Leibniz terms of $b'''$, and uses $C=TL$. If $F(u)=\int_0^u f(s)\,ds$ and $J=\int_0^T F(u)^2\,du$, integration by parts gives $\int_0^T f(V1)\,du=-J$. The first-order term of $x'(T)$ vanishes with the mean. The Volterra series bounds the remaining velocity after the term $-\lambda^2J$ by $\lambda L(\lambda C)^2/(1-\lambda C)$ in absolute value. The script certifies the interval
$$
x'(5)\in
\left[\frac{-5069702239}{24435647770764071517038837760},
\frac{-3041820383}{24435647770764071517038837760}\right].
$$
A new rectangle on $[0,5/4]$, forward along $X=e_1$ and backward along $X=0$, gives $z=\frac{83349}{247975305543680}e_1$ for this profile and zero in flat space. It samples only part of the first copy. Smooth example profiles obeying these same finite constraints can also be constructed directly by using third derivatives of two smooth compactly supported bumps and choosing $\lambda$ with the sup norm bound above.

## Scope and related work

The proof concerns linear Levi-Civita holonomy on a finite deterministic transcript of supplied coordinate paths. Additional subwindow data can distinguish a given collision. If one can read all subwindow rectangles with fixed offsets spanning the screen, differentiation recovers $K$. Geometry-dependent probes may record the wave through their paths or separations. Flanagan and collaborators construct observables from transport around loops involving observer worldlines and geodesic joins, and relate the geodesic-observer case to transverse Jacobi propagators. Harte's second-order analysis already describes a velocity kick for initially comoving probes. The contribution here is the finite marked-transcript obstruction with an exact rational control. [Flanagan, Grant, Harte and Nichols, §§III.1–III.2](https://arxiv.org/html/1912.13449) · [Harte, §6](https://arxiv.org/abs/1502.03658) · [Experiment #961](https://github.com/the-omega-institute/trureturing-experiments/issues/961)
