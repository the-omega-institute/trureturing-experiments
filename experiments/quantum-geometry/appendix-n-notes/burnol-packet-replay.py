from math import factorial
from os import environ
from flint import acb, arb, ctx, fmpz_poly, fmpq_poly, arb_mat, __version__

ctx.prec = int(environ.get("BURNOL_BITS", "256"))
pi, ln10 = arb.pi(), arb(10).log()
I = acb(0, 1)
one, zero = fmpz_poly([1]), fmpz_poly()
X = fmpz_poly([0, 1])
D = one - X**2
derivatives = [one]
for m in range(8):
    V = derivatives[-1]
    derivatives.append(V.derivative()*D**2 + V*(4*m*X*D - 2*X))

def polynomial_value(coefficients, x):
    total = acb(0)
    for c in reversed(coefficients):
        total = total*x+c
    return total

def show(*values):
    print(*(v.str(56) if isinstance(v, (arb, acb)) else v for v in values),
          sep=" | ", flush=True)

def quad(f, a, b, bits=185):
    tol = arb(2)**(-bits)
    result = acb.integral(f, a, b, rel_tol=tol, abs_tol=tol, eval_limit=300000, depth_limit=200)
    assert result.is_finite(), (a, b, bits)
    return result

cut = arb(1)-arb(1)/1024
enddelta = 1-cut**2

def end_bound(m):
    v = 1/enddelta
    assert v > 2*m
    return 2*(1-cut)*factorial(m)*2**m*v**m*(-v/2).exp()

def bump(x, m=0):
    d = 1-x*x
    return (-1/d).exp()*derivatives[m](x)/d**(2*m)

def derivative_bound(m):
    if m == 0:
        return arb(1)
    return factorial(m)*(4*m/arb(1).exp())**m

def absolute_bump(coeff, order):
    midpoints = [c.mid() for c in coeff]
    degree = order+2*(len(coeff)-1)
    numerator = sum((fmpq_poly(derivatives[m])*fmpq_poly(D**(2*(degree-m)))
                     * c.fmpq() for j,c in enumerate(midpoints)
                     if not c.is_zero() for m in (order+2*j,)), fmpq_poly())
    roots = sorted((z.real for z,m in numerator.numer().complex_roots()
                    if z.imag.is_zero() and not z.real.is_zero()
                    and z.real > 0 and z.real < cut))
    def f(x,_):
        return sum(c*bump(x,order+2*j) for j,c in enumerate(midpoints)
                   if not c.is_zero())
    error = 2*sum(c.rad()*derivative_bound(order+2*j) for j,c in enumerate(coeff))
    size = sum(abs(c)*derivative_bound(order+2*j) for j,c in enumerate(midpoints))
    left, integral = arb(0), arb(0)
    for root in roots+[cut]:
        right = root.lower()
        assert left < right
        witness = numerator(((left+right)/2).mid().fmpq())
        assert witness != 0
        integral += (1 if witness > 0 else -1)*quad(f,left,right,137).real
        error += 2*(root.upper()-right)*size
        left = root.upper()
    error += sum(abs(c)*end_bound(order+2*j) for j,c in enumerate(midpoints))
    return 2*integral+arb(0,error.upper())

def even_integral(f, tail, bits=183):
    return 2*quad(f, 0, cut, bits) + acb(arb(0, tail.upper()))

Z = even_integral(lambda x, _: bump(x), end_bound(0)).real
assert Z.rad() < arb("1e-53")
B = {0: arb(1)}
show("python-flint", __version__, "Z", Z)
for m in (2, 4, 6, 8):
    B[m] = absolute_bump([arb(1)],m)/Z
    assert B[m].rad() < arb("1e-23")
    assert B[m] < 2/Z*factorial(m)*(4*m/arb(1).exp())**m
    show("B", m, B[m])

def seed(h, z):
    w = h*z
    error = arb(0,(end_bound(0)*abs(w.imag).exp()).upper())
    return (2*quad(lambda x, _: bump(x)*(w*x).cos(),0,cut)+acb(error,error))/Z

def interpolate(nodes, values):
    coeff = [acb(0) for _ in nodes]
    for j, u in enumerate(nodes):
        p, den = [acb(1)], acb(1)
        for k, v in enumerate(nodes):
            if k == j:
                continue
            den *= u-v
            p = [-v*a+b for a,b in zip(p+[acb(0)], [acb(0)]+p)]
        for k, value in enumerate(p):
            coeff[k] += values[j]*value/den
    return coeff

def peak(zs):
    nodes = [w for z in zs for w in (z,z.conjugate())]
    R0 = max(abs(z) for z in zs)
    h = 1/(4*(R0+1))
    c = interpolate([z*z for z in nodes], [1/seed(h,z) for z in nodes])
    assert all(v.imag.contains(0) for v in c)
    for w in nodes:
        assert (polynomial_value(c,w*w)*seed(h,w)).contains(1)
    if len(zs) == 1:
        z = zs[0]
        # Evenness cancels the t*eta factor in the equal-target slope.
        assert abs(c[1]) < 2*h*h*(abs(z.imag)*h).cosh()
        inverse = 1/seed(h,z)
        signed_slope = inverse.real/(2*I*z.real*z.imag)
        show("peak/signed slopes", z, c[1].real, abs(signed_slope))
    results = []
    for m in (0,2):
        d = [(-1)**j*v.real / h**(2*j+m) for j,v in enumerate(c)]
        result = absolute_bump(d,m)/Z
        assert result.rad() < arb("1e-18")
        if m == 0:
            assert result >= 1/((abs(zs[0].imag)).exp())
        results.append(result)
    R = max(R0, 6*(results[0]+results[1])+1)
    return R0,h,results,R, c

def pair(z):
    t, e = z.real, abs(z.imag)
    W = (2*acb(e,t)).sinh()/(4*acb(e,t))
    A = (2*e).sinh()/(4*e)+(2*t).sin()/(4*t)
    P, Q, J = A+arb(1)/2+W.real, A-arb(1)/2-W.real, W.imag
    return (1/(min(arb(1),abs(t))*e.sinh()), 1/(Q-J*J/P).sqrt(),
            1/(P-J*J/Q).sqrt(),
            (- (t*t-e*e), 2*t*e), P,Q,J)

def mean(r,e):
    e = abs(e)
    if r <= e:
        return e
    return 2/pi*((r*r-e*e).sqrt()+e*(e/r).asin())

def check_mean(r,e):
    a = (e/r).asin()
    primitive = lambda x,_: e+r*x.sin()
    quadrature = (quad(primitive,-a,pi+a)-quad(primitive,pi+a,2*pi-a))/(2*pi)
    v = mean(r,e)
    assert v.overlaps(quadrature.real)
    show("mean",r,e,v,quadrature)
    return v

def L(T):
    return T/(2*pi)*((T/(2*pi)).log()-1)+arb(7)/8

def error(T):
    return arb(".111")*T.log()+arb(".275")*T.log().log()+arb("2.450")+arb(".2")/T

def nzeros(t):
    return int(t.zeta_nzeros().unique_fmpz())

def tail(T, N=None):
    # Upper bound for both signs, first using the reciprocal fourth.
    A = (T/(2*pi)).log()
    main = (A+arb(1)/3)/(6*pi*T**3)
    slope = arb(".111")+arb(".275")/T.log()
    boundary = error(T) if N is None else L(T)-N
    return 2*(main+(boundary+error(T)+slope/4)/T**4)

def brent_tail(T,N):
    A0,A1,A2 = arb("2.067"), arb(".059"), arb(1)/150
    return 2*(( (T/(2*pi)).log()+arb(1)/3)/(6*pi*T**3)
              + (L(T)-N)/T**4 + (8*(A0+A1*T.log())+A1+A2)/T**5)

def jensen(z, heights):
    distances = sorted(abs(acb(s*g)-z) for g in heights for s in (1,-1))
    n = len(distances)
    if n == 0:
        return -abs(z.imag), arb(0)
    rho = ((pi*n/2)**2+z.imag**2).sqrt()
    all_bound = n*rho.log()-sum(d.log() for d in distances)-mean(rho,z.imag)
    # The stationarity equation on each interval can check the global optimum.
    best,r_best,prefix = -abs(z.imag), arb(0), arb(0)
    for j,d in enumerate(distances,1):
        prefix += d.log()
        r = ((pi*j/2)**2+z.imag**2).sqrt()
        if r >= d and (j == n or r <= distances[j]):
            test = j*r.log()-prefix-mean(r,z.imag)
            if test > best:
                best,r_best = test,r
    if rho > distances[-1]:
        assert best >= all_bound.lower() or all_bound.overlaps(best)
    return best, r_best

def critical_bandwidth(z, heights):
    """Supremum of the specified-zero Jensen sum divided by the circle mean."""
    distances = sorted(abs(acb(s*g)-z) for g in heights for s in (1,-1))
    e=abs(z.imag)
    scores, prefix = [arb(0)], arb(0)
    for j,d in enumerate(distances,1):
        prefix += d.log()
        def score(r):
            return j*r.log()-prefix
        def derivative_sign(r):
            a=(r*r-e*e).sqrt()
            return j*(1+e*(e/r).asin()/a)-score(r)
        if derivative_sign(d) < 0:
            continue
        lo=d.lower()
        hi=(distances[j] if j<len(distances) else 4*distances[-1]).upper()
        if derivative_sign(hi) > 0:
            if j<len(distances):
                continue
            while derivative_sign(hi) > 0:
                hi*=2
        assert derivative_sign(lo) > 0 and derivative_sign(hi) < 0
        for _ in range(110):
            mid=(lo+hi)/2
            test=derivative_sign(mid)
            if test > 0:
                lo=mid
            elif test < 0:
                hi=mid
            else:
                raise ArithmeticError("widen working precision")
        r=lo.union(hi)
        scores.append(score(r)/mean(r,e))
    return max(scores)

def count_check(R, heights):
    T = (R*R-arb(1)/4).sqrt()
    included = [g for g in heights if g <= R]
    assert len(included) == nzeros(R)
    assert 2*len(included) <= 2*(L(R)+error(R)).floor()
    return included, T

def bits_for_ratio(c,d,p,q):
    x = c*q//(d*p)
    return max(0,(x.bit_length()-1)//2)

cases = [[acb(arb(t),arb(e))] for t,e in [
    ("1",".25"),("1",".05"),("1",".01"),("5",".1"),("14.134725",".1"),("14.134725",".01")]]
cases += [[acb(1,arb(".1")),acb(arb(t),arb(".1"))] for t in ("2","1.1","1.01")]
for e in map(arb,[".5",".25",".1"]):
    check_mean(arb(1),e)
assert mean(arb(1),arb(".25")) > 2/pi+arb(".25")**2/pi
assert mean(arb(1),arb(".5")) < 2/pi+arb(".5")**2/2
assert mean(arb(1),arb(1)) == arb(1)
peak_data = [peak(zs) for zs in cases]
for zs,(R0,h,(J0,J2),R,c) in zip(cases,peak_data):
    for z in zs:
        Bmin,Smin,Pmin,(v,w),P,Q,J = pair(z)
        jetL2 = ((Q*v*v-2*J*v*w+P*w*w)/(P*Q-J*J)).sqrt()
        show("single orbit",z,Bmin,Smin,Pmin,jetL2)
        assert 3*(J0+J2)>1+z.real**2 and R>=2*z.real**2+3
    if len(zs)==2:
        def kernel(x,j):
            t,e=zs[j//2].real,zs[j//2].imag
            return (t*x).sin()*(e*x).sinh() if j%2 else (t*x).cos()*(e*x).cosh()
        G=arb_mat([[2*quad(lambda x,_: kernel(x,i)*kernel(x,j),0,1).real
                    for j in range(4)] for i in range(4)])
        assert G.det() > 0
        inv=G.inv()
        show("joint signed L2 minima",inv[1,1].sqrt(),inv[3,3].sqrt())
    # A dyadic ceiling with fixed denominator makes the selected cutoff exact.
    R_exact = (R.upper()*1024).ceil()/1024
    show("peak",len(zs),R0,h,J0,J2,R,R_exact)
    show("squared separation",min(abs(x*x-y*y) for i,x in enumerate(
        [w for z in zs for w in (z,z.conjugate())]) for y in
        [w for z in zs for w in (z,z.conjugate())][i+1:]))

def fourth_head(heights):
    return 2*sum(1/(1+g*g)**2 for g in heights)

def definite_count(R):
    T = (R*R-arb(1)/4).sqrt()
    n = nzeros(R)
    assert nzeros(T) == n
    assert 2*n <= 2*(L(R)+error(R)).floor()
    return n,T

def density_jensen(z,n,T,heights,H):
    # Each paired product of distances is <= gamma^2 + a.
    a = abs(z)**2+arb(1)/4
    rho = ((pi*n)**2+z.imag**2).sqrt()
    assert rho > (T*T+arb(1)/4).sqrt()+abs(z)
    # Keep the verified prefix exact, then integrate the Stieltjes lower count.
    gh = len(heights)
    prefix = sum((abs(acb(s*g)-z)).log() for g in heights for s in (1,-1))
    two_pi = 2*pi
    log_two_pi = two_pi.log()
    def kernel(y, analytic):
        main = y.exp()/two_pi*(y-log_two_pi-1)+arb(7)/8
        err = (arb(".111")*y+arb(".275")*y.log(analytic=analytic)
               +arb("2.450")+arb(".2")*(-y).exp())
        return 2*(main-err-gh)/(1+a*(-2*y).exp())
    improved = (2*gh*rho.log()-prefix +
                (n-gh)*(rho*rho/(T*T+a)).log() +
                quad(kernel,H.log(),T.log(),142).real-mean(rho,z.imag))
    coarse = 2*n*(rho/((T*T+arb(1)/4).sqrt()+abs(z))).log()-mean(rho,z.imag)
    assert improved > coarse
    return improved,coarse,rho

def coarse_killer(zs,R,n,heights,H):
    u = [w*w for z in zs for w in (z,z.conjugate())]
    degree = n+len(u)-1
    h = 1/(4*(R+1))
    log_coefficients = []
    for j in range(0,len(u),2):
        v = u[j]
        # The conjugate Lagrange term has the same bound.
        exact_nodes = [w for k,w in enumerate(u) if k!=j]+[g*g for g in heights]
        base = arb(4).log()+sum(((1+abs(w))/abs(v-w)).log() for w in exact_nodes)
        rest = (n-len(heights))*(1+(1+abs(v))/(H*H-abs(v))).log()
        log_coefficients.append(base+rest)
    log_jet = []
    for m in (0,2):
        order=2*degree+m
        s=(2/Z).log()+arb(order+1).lgamma()+order*(4*order/(arb(1).exp()*h)).log()
        log_jet.append([v+s for v in log_coefficients])
    return log_jet

def crossover(z,heights):
    # On each plateau n the condition is R < pi*n-|z|.
    entries, exits = [],[]
    active = False
    for j,g in enumerate(heights,1):
        if active and boundary < g:
            exits.append(boundary)
            active=False
        boundary=pi*j-abs(z)
        if g < boundary and not active:
            entries.append(g)
            active=True
    # Above 1500, Trudgian + geometry ensures this for all larger R.
    H=arb(1500)
    U=(H*H-arb(1)/4).sqrt()
    assert pi*(L(U)-error(U)) > H+abs(z)
    assert pi*((U/(2*pi)).log()/(2*pi)-arb(".111")/U-
              arb(".275")/(U*U.log())) > 1
    return entries, exits

def smallest_depth_for_log(logC, error_exp, upper):
    r = logC/arb(2).log()
    if upper:
        # The exact rational inputs are (2^bits,1,1,2^error_exp).
        bits = int(r.upper().ceil().unique_fmpz())
        return bits, max(0,(bits+error_exp)//2)
    return max(0,int(((r+error_exp)/2).lower().floor().unique_fmpz()))

H=arb(1500)
first=acb.zeta_zeros(1,1100)
assert all(z.real == arb(1)/2 for z in first)
assert all(a.imag < b.imag for a,b in zip(first,first[1:]))
heights=[z.imag for z in first if z.imag < H]
assert len(heights) == nzeros(H) == 1069
show("zero verification",len(first),first[-1],H,len(heights))
Sfinite=fourth_head(heights)
def actual_tail_interval(T,N):
    # BPT remainder for phi(t)=(1+t^2)^(-2).
    a0,a1,a2=arb("2.067"),arb(".059"),arb(1)/150
    f=(1+T*T)**-2
    fp=4*T/(1+T*T)**3
    err=2*(a0+a1*T.log())*fp+(a1+a2)*f/T
    def term(j):
        d=2*j+3
        return (-1)**j*(j+1)/T**(2*j)*(
            (T/(2*pi)).log()/d+arb(1)/(d*d))
    main=sum(term(j) for j in range(10))/(2*pi*T**3)
    series_error=abs(term(10))/(2*pi*T**3)
    return 2*(main+(L(T)-N)*f+arb(0,(err+series_error).upper()))

S4_gen=Sfinite+actual_tail_interval(H,len(heights))
show("S4 enclosure",S4_gen,"finite",Sfinite)
for R_int in (50,100,200,403,500,1000):
    R=arb(R_int)
    subset,T=count_check(R,heights)
    count,_=definite_count(R)
    assert count == len(subset)
    exact_moment=S4_gen-fourth_head(subset)
    show("window",R_int,2*count,tail(T),tail(T,count),brent_tail(T,count),exact_moment)
    for zs in cases[:6]:
        z=zs[0]
        best,rho=jensen(z,subset)
        coarse_rho=pi*count
        D=R+abs(z)
        admissible_rho = coarse_rho if coarse_rho > D else D
        coarse=2*count*(admissible_rho/D).log()-2*admissible_rho/pi-abs(z.imag)
        show("window Jensen",R_int,z,best/ln10,rho,coarse/ln10,
             critical_bandwidth(z,subset))
for zs in cases:
    for z in zs:
        enters,exits=crossover(z,heights)
        show("crossover",z,[v.str(35) for v in enters],[v.str(35) for v in exits])

show("benchmark columns", "index", "R_E", "2N_+", "d_poly", "theta",
     "log10 C", "log_plain_gen_only / ln10", "K", "N_UB", "R_N")
for index,(zs,(R0,h,(J0,J2),R,c)) in enumerate(zip(cases,peak_data),1):
    R = (R.upper()*1024).ceil()/1024
    n,T = definite_count(R)
    theta = brent_tail(T,n)
    assert theta <= tail(T) and R < 3000175332800
    J0K,J2K=coarse_killer(zs,R,n,heights,H)
    jets_sum = [a+((b-a).exp()+1).log() for a,b in zip(J0K,J2K)]
    largest=max(v.upper() for v in jets_sum)
    log_sum=largest+sum((v-largest).exp() for v in jets_sum).log()
    Dsum=arb(3).log()+log_sum
    log_tail=2*Dsum+theta.log()
    # Add 4q target mass for the hypothetical simple targets.
    log_C=log_tail+(1+4*len(zs)*(-log_tail).exp()).log()
    # The hypothetical targets are simple, with four points per orbit.
    S4_aug = S4_gen + sum(4/(1+z.real**2)**2 for z in zs)
    log_plain_gen_only = 2*Dsum+S4_gen.log()
    log_plain_aug = 2*Dsum+S4_aug.log()
    K,Nub = smallest_depth_for_log(log_C,10,True)
    if index <= 3:
        assert bits_for_ratio(1<<K,1,1,1<<10)==Nub
    show("benchmark",index,R,2*n,n+2*len(zs)-1,theta,
         log_C/ln10,log_plain_gen_only/ln10,K,Nub,Nub+2)
    show("log_plain_aug / ln10",index,log_plain_aug/ln10)
    for j,z in enumerate(zs):
        lower,coarser,rho=density_jensen(z,n,T,heights,H)
        # Lower bound for this specific jets proxy; not for actual minimum depth.
        Nproxy = smallest_depth_for_log(2*(arb(3).log()+lower)+theta.log(),10,False)
        show("channel",index,j+1,lower/ln10,coarser/ln10,rho,
             J0K[j]/ln10,J2K[j]/ln10,jets_sum[j]/ln10,Nproxy)
assert bits_for_ratio(128,1,1,16)==5
