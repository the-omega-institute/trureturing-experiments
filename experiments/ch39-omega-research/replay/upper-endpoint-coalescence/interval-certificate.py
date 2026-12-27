from fractions import Fraction as Q
from math import factorial, isqrt, prod
from functools import lru_cache

# All interval endpoints are integer multiples of 10^-70.
scale = 10**70
degree = 20
radius = 100
step = Q(1,1000)

def box(lo, hi=None):
    if hi is None:
        hi = lo
    return int(Q(lo)*scale//1), -int(-Q(hi)*scale//1)

def add(a,b):
    return a[0]+b[0], a[1]+b[1]

def neg(a):
    return -a[1], -a[0]

def mul(a,b):
    products = [x*y for x in a for y in b]
    return min(products)//scale, -(-max(products)//scale)

def magnitude(a):
    return max(abs(a[0]),abs(a[1]))

zero = box(0)
one = box(1)

def sqrt_interval(x):
    k = isqrt(x.numerator*scale**2//x.denominator)
    return Q(k,scale), Q(k+1,scale)

def atan_bounds(x):
    s = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(48))
    return s,s+x**97/97

a,b = atan_bounds(Q(1,5))
c,d = atan_bounds(Q(1,239))
pi_lo, pi_hi = 16*a-4*d,16*b-4*c

def moment(p, n, t):
    k, odd = divmod(2*p+n,2)
    if not odd:
        return box(Q(factorial(k),1)/t**(k+1))
    lo = sqrt_interval(pi_lo/t)[0]
    hi = sqrt_interval(pi_hi/t)[1]
    rat = prod(Q(2*j+1,2) for j in range(k+1))/t**(k+1)
    return box(rat*lo,rat*hi)

def coefficient(n):
    return sum(Q((-1)**j, factorial(j)*factorial(n-2*j))*
               Q(2*(-1)**(n-2*j)+2**(n-2*j),3)
               for j in range(n//2+1))

def polynomial_constant(a):
    return [a]+[zero]*degree

def plus(A,B):
    return [add(a,b) for a,b in zip(A,B)]

def minus(A,B):
    return plus(A,[neg(b) for b in B])

def times(A,B):
    C = [zero]*(degree+1)
    for i,a in enumerate(A):
        if a == zero:
            continue
        for j,b in enumerate(B[:degree+1-i]):
            if b != zero:
                C[i+j] = add(C[i+j],mul(a,b))
    return C

def scale_by(c,A):
    return [mul(box(c),a) for a in A]

def moment_jet(p,t):
    H = [mul(box(coefficient(n)*step**n),moment(p,n,t))
         for n in range(degree+1)]
    G = [mul(box((Q(n+3,3)*coefficient(n+3)+
                  (coefficient(n-1)/3 if n else 0))*step**n),
             moment(p,n+3,t)) for n in range(degree+1)]
    assert H[1:3]==[zero,zero] and G[1]==zero
    return H,G

def moment_bound(p,t):
    return 2*Q(factorial(p),1)/(t-Q(1,2))**(p+1)

def slope_bound(p,t):
    # At |beta|=1/10, majorize the derivative by
    # (100/3)(sqrt(v)*2+v/5) exp(v/2)*2, plus v^2/30 K.
    # 2 sqrt(v) <= 1+v.
    return Q(100,3)*(moment_bound(p,t)+Q(6,5)*moment_bound(p+1,t))+moment_bound(p+2,t)/30

def permanent_bound(rows):
    # The full absolute coefficient norm at radius 100 is bounded
    # by the row maxima product times n!.
    return factorial(len(rows))*prod(max(row) for row in rows)

D,C,P,Db,Cb,Pb = [],[],[],[],[],[]
for j in range(1,7):
    t = (j-Q(1,2*j))**2+3
    entries = [moment_jet(p,t) for p in range(7)]
    H = [e[0] for e in entries]
    G = [e[1] for e in entries]
    h = [moment_bound(p,t) for p in range(7)]
    g = [slope_bound(p,t) for p in range(2)]
    D.append([scale_by(t**4/(n*factorial(n)),minus(times(H[0],H[n+1]),times(H[1],H[n]))) for n in range(1,6)])
    C.append(scale_by(t**4,minus(times(H[0],G[1]),times(H[1],G[0]))))
    P.append(scale_by(t**4,times(H[0],H[0])))
    Db.append([t**4/(n*factorial(n))*(h[0]*h[n+1]+h[1]*h[n]) for n in range(1,6)])
    Cb.append(t**4*(h[0]*g[1]+h[1]*g[0]))
    Pb.append(t**4*h[0]**2)

@lru_cache(None)
def determinant(rows):
    if not rows:
        return polynomial_constant(one)
    col = 5-len(rows)
    ans = polynomial_constant(zero)
    for i,row in enumerate(rows):
        term = times(D[row][col],determinant(rows[:i]+rows[i+1:]))
        ans = plus(ans,term) if i%2==0 else minus(ans,term)
    return ans

W, Wb = [],[]
for j in range(6):
    rows = tuple(i for i in range(6) if i!=j)
    W.append(scale_by((-1)**j,determinant(rows)))
    Wb.append(permanent_bound([Db[i] for i in rows]))

def tail(bound):
    return box(bound/Q(radius**(degree+1)))[1]

def sign_and_bound(A,b):
    variation = sum(magnitude(a) for a in A[1:])+tail(b)
    if A[0][0]>variation:
        return 1
    assert A[0][1]<-variation
    return -1

N = polynomial_constant(zero)
S = polynomial_constant(zero)
Nb,Sb = Q(0),Q(0)
for w,wb,p,pb,c,cb in zip(W,Wb,P,Pb,C,Cb):
    N = plus(N,scale_by(sign_and_bound(w,wb),times(w,p)))
    S = plus(S,times(w,c))
    Nb += wb*pb
    Sb += wb*cb
S = scale_by(sign_and_bound(S,Sb),S)
assert N[0][0]>0 and S[0][0]>0 and N[1]==zero and S[1]==zero and N[2]==zero

def relative(a,b):
    # Return exact Fraction enclosure, with positive denominator.
    assert b[0]>0
    values = [Q(x,y) for x in a for y in b]
    return min(values),max(values)

def normalized(A,bound):
    coeffs = [relative(a,A[0]) for a in A]
    rem = Q(tail(bound),A[0][0])
    return coeffs,rem

nc,nr = normalized(N,Nb)
sc,sr = normalized(S,Sb)
gain = sc[2][0]-nc[2][1]
loss = sum(max(abs(sc[n][0]-nc[n][1]),abs(sc[n][1]-nc[n][0])) for n in range(3,degree+1))+nr+sr
lo,hi = gain-loss,sc[2][1]-nc[2][0]+loss
print('normalized signal minus noise / h^2:',float(lo),float(hi))
print('second coefficient:',*(float(v) for v in sc[2]))
print('higher-order bound:',float(loss))
print('normalized determinant remainder bounds:',float(nr),float(sr))
assert Q(15,10**8)<lo<=hi<Q(17,10**8)
# Also compare with the previously certified zero-coupling amplification.
base = relative(N[0],S[0])
assert Q('3811441.155351')<base[0]<=base[1]<Q('3811441.155352')
print('zero amplification:',*(float(v) for v in base))
# Bound the normalized signal over the window, to convert the difference to amplification.
signal_variation = sum(max(abs(l),abs(u)) for l,u in sc[1:])+sr
assert signal_variation<Q(1,10**6)
assert lo/(1+signal_variation)>Q(149,10**9)
assert hi/(1-signal_variation)<Q(171,10**9)
assert lo/(1+signal_variation)>Q(159,10**9)
assert hi/(1-signal_variation)<Q(160,10**9)
