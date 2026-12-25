# High-momentum trace positivity on fixed envelope spaces

Use a fixed repaired and cubic-corrected scalar list on the smooth late radiation branch. Assume that both logarithmic moments vanish,
\[
 A_{\log}=\sum_i w_i m_i^2\log m_i=0,
 \qquad J=\sum_i w_i\alpha_i\log m_i=0,
 \qquad w_i=c_i\alpha_i^2 .
\]
In this family \(I=\sum_i w_i/m_i^2=482/3087>0\). Fix a bounded stretched-time interval and a finite-dimensional real space of smooth envelopes compactly supported inside it. At every sufficiently late center, the exact high-momentum null form is strictly positive on all nonzero envelopes in the space. The trace covariance itself then has the same sign on this space for sufficiently large spatial momentum at that center. [High-momentum limit](../corrected-trace-null-limit/README.md) · [Positive stationary profile](https://github.com/the-omega-institute/trureturing-experiments/pull/3643)

## Leading jets in stretched time

Let \(K(t,s)\) be the compressed null kernel and \(h=H(0)\). Write \(u=1+ht\), \(v=1+hs\). In the zero-log case its leading profile comes from the positive stationary measure \(\mu\) of the four-bridge mass term. In stretched time this profile is
\[
 K_0(t,s)=I h^6\int u^{i\omega-4}v^{-i\omega-4}\,d\mu(\omega).
\]
The measure has strictly positive density and an exponential moment. For any fixed finite pair of derivative orders \(a,b\), the finite outgoing expansion yields
\[
 \partial_t^a\partial_s^b K(t,s)=I h^{6+a+b}
 \left[\int (i\omega-4)_{\underline a}
                  (-i\omega-4)_{\underline b}\,d\mu(\omega)+O(h)\right]
 \tag{1}
\]
uniformly on the fixed stretched square, where \((z)_{\underline a}=z(z-1)\cdots(z-a+1)\). The derivative of \(K_0\) has the extra factors \(u^{i\omega-4-a}v^{-i\omega-4-b}\), which differ from one in the integral by \(O(h)\) using one more finite moment.

For the exact remainder in (1), use the fixed-order Taylor and radial-subtraction estimate in the stationary-profile proof, with Taylor degree \(N\ge6+a+b\) and enough outgoing trial terms for \(a+b+2\) endpoint derivatives of \(L\). It gives a remainder \(O(h^{N+1})\) in that stretched jet norm. Its constants are uniform on the fixed square because the differentiated metric bounds and radial coefficient estimates hold there. In the finite heat terms, each extra stretched endpoint derivative gains one power of \(h\). The signed two-bridge mass contribution cancels for general scaled metric. After the two moment cancellations, the remaining terms beyond \(K_0\) start at order \(h^8\) in \(K\), so their \(a,b\) jets are \(O(h^{8+a+b})\). These estimates prove (1) for each fixed pair of derivative orders.

## Moment cancellation survives integration

For an envelope \(f\) write \(M_j(f)=\int t^j f(t)\,dt\). If \(f\ne0\), the least \(n\) with \(M_n(f)\ne0\) exists. Its Fourier transform is entire by compact support. Vanishing of every moment would make every Taylor coefficient vanish and then Fourier uniqueness would give \(f=0\).

If \(f,g\) have least nonzero moment orders \(n,m\), expand the kernel first in \(t\) through order \(n\) and then in \(s\) through order \(m\). The moment conditions retain precisely the \(t^ns^m\) term at the first surviving order. Taylor terms of higher order are bounded using (1) on the square, with orders \((n+1,m)\), \((n,m+1)\), and \((n+1,m+1)\) for the two single remainders and their product. Thus
\[
 \iint f(t)K(t,s)g(s)\,dt\,ds
   = I h^{6+n+m}\frac{M_n(f)M_m(g)}{n!m!}
          \int (i\omega-4)_{\underline n}
                   (-i\omega-4)_{\underline m}\,d\mu
     +O(h^{7+n+m}).
 \tag{2}
\]
The Taylor expansion can be taken on the convex hull of the window and its center, a fixed bounded interval. With \(g=f\), the polynomial in (2) has squared modulus with strictly positive integral. This proves strict late positivity for each fixed nonzero real envelope and gives the exact power \(h^{6+2n}\) of the first nonzero term.

## A finite-dimensional uniform statement

In a finite-dimensional space \(E\) choose a basis \(f_a\) with distinct first nonzero moment degrees \(n_a\). Successively take the smallest moment index with a nonzero functional on the remaining subspace, choose a vector outside its kernel, and restrict to that kernel. The moment argument above ensures that every nonzero remaining subspace admits such an index. Scale each basis vector to have \(M_{n_a}(f_a)/n_a!=1\).

Divide the \(a,b\) entry of the form by \(Ih^{6+n_a+n_b}\). By (2), the resulting finite matrix tends to the Gram matrix of the polynomials \((i\omega-4)_{\underline{n_a}}\) in \(L^2(\mu)\). These polynomials are linearly independent by their distinct degrees. The density of \(\mu\) makes their Gram matrix positive definite. The smallest eigenvalue of the rescaled matrix is therefore bounded away from zero at late times. Equivalently, for the chosen basis and fixed \(E\), there are \(c>0\) and a late threshold such that for all real coefficients
\[
 \iint \Big(\sum_a q_a f_a(t)\Big)K(t,s)
             \Big(\sum_b q_b f_b(s)\Big)\,dt\,ds
       \ge c h^6\sum_a h^{2n_a}|q_a|^2 .
\]

Fix such a late center. On the coefficient unit sphere the norms of any fixed number of envelope derivatives are bounded, since the span is finite-dimensional. The high-momentum estimate is uniform there after division by external spatial momentum. For tests with temporal carrier \(p+\sigma/p\) and fixed \(\sigma\), its error tends to zero as \(p\to\infty\). The positive lower bound transfers to the covariance fiber for sufficiently large \(p\) depending on the center and \(E\). The finding concerns envelopes in a fixed space and permits that momentum threshold to grow at late centers. The comparison estimate is also uniform in late centers on this fixed stretched interval. The scaled outgoing bounds give uniform differentiated bounded-momentum modes and uniform high-momentum symbol remainders. All integrations by parts in the pair estimate use these bounds and compact envelope seminorms. Thus for any fixed \(\delta>0\), the actual fiber is positive on \(E\) for all sufficiently late centers and all \(p\ge h^{-(6+2n_{\max}+\delta)}\), since \(\log(2+p)/p=o(h^{6+2n_{\max}})\) uniformly in this range. Exact positivity on the unrestricted space, including envelopes whose cancellation order grows as \(h\to0\), remains open.

## Replay

The Python companion computes the exact finite Gram matrix for first nonzero moment orders \(0,1,2\). The leading principal minors are strictly positive.
