from flint import arb,acb,ctx
ctx.prec=76
h=(arb(3)/2).log()
low=arb('-.57450196874134478')+arb(0,'1e-16')
Ts=[arb(x)+arb(0,'1e-15') for x in ['-.574187765964755','-.574355506436206','-.574422137022657']]
orig=low.acos();start=[c.acos() for c in Ts]
found={}
pi=arb.pi()
for k in range(20000):
    # Scan open intervals in their actual time order.
    for sgn in [1,-1]:
        off=2*pi*(k+(sgn<0))
        origin=(off+sgn*orig)/h
        N=origin.zeta_nzeros().unique_fmpz()
        assert N is not None
        for j,t in enumerate(start):
            if j in found: continue
            end=(off+sgn*t)/h
            Q=end.zeta_nzeros().unique_fmpz()
            assert Q is not None
            if N==Q:continue
            idx=int(min(N,Q))+1
            z=acb.zeta_zero(idx)
            x=(z.imag*h).cos()
            assert low<x<Ts[j]
            found[j]=idx
            print(j,idx,z.imag.str(14),x.str(14),'period',k,flush=True)
    if len(found)==len(Ts):break
assert len(found)==len(Ts)
