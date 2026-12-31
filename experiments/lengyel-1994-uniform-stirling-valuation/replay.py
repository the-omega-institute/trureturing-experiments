from math import comb
from random import Random

def v2(n):
    return (n & -n).bit_length() - 1 if n else float("inf")

def hseries(xs, bound, mod):
    a = [1] + [0]*bound
    for x in xs:
        for i in range(1, bound+1):
            a[i] = (a[i] + x*a[i-1]) % mod
    return a

# 1. Exact coefficient pairing for every odd exponent through 4k+1;
# independent complete homogeneous dynamic program for S(k+d,k).
pair = 0
stir_cells = 0
for m in range(4, 9):
    k=1<<m
    M=1<<(2*m-1)
    s=hseries(range(1,k+1),4*k+1,M)
    a=hseries((j*j for j in range(1,k//2)),2*k,M)
    stir_cells += k*(4*k+1)
    for r in range(2*k+1):
        n=k+2*r+1
        assert s[2*r+1] == ((k//2)*n*a[r])%M
        pair += 1

# 2. Independent test of the coefficient classification, including each
# perturbation's individual divisibility and exact omitted-term valuation.
pert = 0
anchor = 0
triangle = 0
newton = 0
for m in range(4, 13):
    k=1<<m
    q=k//4
    assert len({i*(i+1)//2 % q for i in range(q)}) == q
    triangle += q
    M=1<<(m+2)
    E=hseries((8*(i*(i+1)//2) for i in range(q)),m,M)
    D=hseries((4*i*i for i in range(q)),m,M)
    for a in range(1,m+1):
        assert v2(E[a]) >= min(m+2,3*a+m-3-v2(a))
        assert v2(D[a]) >= min(m+2,2*a+m-3-v2(a))
        newton += 2
    for h in range(m+1,m+8):
        for c in [1,3,5,7,33,127,1023,123456789]:
            r=c*(1<<(h-1))-2*q-1
            # Huge top indices allowed; only small lower index, so exact integer.
            base = comb(r+q-1,q-1)
            assert v2(base)==m-1
            total=base%M
            for a in range(m//3+1):
                for b in range(m//2+1):
                    if a+b==0 or 3*a+2*b>=m+2:
                        continue
                    term=E[a]*D[b]*comb(r-b+q-1,q+a-1)%M
                    assert term%(1<<m)==0
                    total=(total+term)%M
                    pert += 1
            assert v2(total)==m-1
            anchor += 1

# 3. Independent inclusion-exclusion theorem test at much larger n, exact
# arithmetic modulo a sufficient power of two (never uses pairing formula).
checks=0
rng=Random(20270101)
for m in range(4,11):
    k=1<<m
    target=(k-1)+(2*m-2)
    M=1<<(target+1)
    coeff=[comb(k,j)*(-1 if j%2 else 1) for j in range(1,k+1)]
    for h in [m+1,m+2,m+5,m+11,m+31]:
        for c in [1,3,5,127,123456789,2*rng.randrange(1<<40)+1]:
            n=c*(1<<h)-1
            res=sum(coef*pow(j,n,M) for j,coef in enumerate(coeff,1))%M
            assert res==1<<target, (m,h,c,res)
            checks+=1

print("PASS", "pair_coefficients",pair,"DP_cells",stir_cells,
      "triangle_values",triangle,"newton_bounds",newton,
      "individual_perturbations",pert,"anchors",anchor,
      "inclusion_exclusion",checks)
