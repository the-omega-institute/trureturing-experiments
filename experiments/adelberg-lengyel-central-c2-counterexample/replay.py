from math import comb, factorial
def v2(n):
    assert n
    return (n & -n).bit_length()-1

def stirling_dp(n,k,M):
    row=[1]+[0]*k
    cells=0
    for i in range(1,n+1):
        for j in range(min(i,k),0,-1):
            row[j]=(j*row[j]+row[j-1])%M
            cells+=1
        row[0]=0
    return row[k],cells

def stirling_ie(n,k,M):
    f=factorial(k)
    vk=v2(f)
    MM=M<<vk
    numer=sum((-1 if (k-j)%2 else 1)*comb(k,j)*pow(j,n,MM)
              for j in range(1,k+1))%MM
    assert numer%(1<<vk)==0
    return (numer>>vk)*pow(f>>vk,-1,M)%M, vk, numer>>vk

def stirling_gf(n,k,M):
    d=n-k
    coeff=[1]+[0]*d
    cells=0
    for j in range(1,k+1):
        for i in range(1,d+1):
            coeff[i]=(coeff[i]+j*coeff[i-1])%M
            cells+=1
    return coeff[d],cells

M=1<<15
values=[]
for h in (5,6):
    c=43
    n=c*(1<<h)-2
    k=c*(1<<(h-1))-1
    a,dc=stirling_dp(n,k,M)
    b,vk,num=stirling_ie(n,k,M)
    g,gc=stirling_gf(n,k,M)
    assert a==b==g
    v=v2(a)
    values.append(v-2*h)
    print(h,n,k,a,v, v-2*h, vk,num,dc,gc)
assert values==[1,2]
print("PASS three independent exact residue algorithms, same c, unequal required j(c)")
