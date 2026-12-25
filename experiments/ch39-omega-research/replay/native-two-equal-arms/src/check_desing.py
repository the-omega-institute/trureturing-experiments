"""Independent exact check of the chart identities m_k = 1 + fac*G_k/D_k (desing.py) at random rational points,
with m_k computed directly from the 12 class sums of gmodel.pkl:
  A = s_sss s_ddd^2/prod_p s_{s_p dd},  B_p = s_{s_p cc} s_ddd^2/(s_{s_p dd} s_{c_q dd} s_{c_r dd}),
  C = s_ccc s_ddd^2/prod_p s_{c_p dd}.
Also checks D_k > 0 at the points.  Usage: python3 check_desing.py CHART [npoints]"""
import sys, pickle, random, sympy as sp
ch=sys.argv[1]; NP=int(sys.argv[2]) if len(sys.argv)>2 else 25
g=pickle.load(open('gmodel.pkl','rb')); CL=g['CL']; S=dict(zip(CL,g['s']))
d=pickle.load(open('desing_%s.pkl'%ch,'rb')); V=list(d['vars'])
xs=sp.symbols('x1:4'); zs=sp.symbols('z1:4')
random.seed(12345)
def rq(lo,hi): return sp.Rational(random.randint(1,10**6),10**6)*(hi-lo)+lo
def armvals(P):
    v=dict(zip([str(s) for s in V],P))
    if ch=='S1': return {xs[0]:1/v['v'],xs[1]:v['x'],xs[2]:v['x'],zs[0]:v['z1'],zs[1]:v['z'],zs[2]:v['z']}, v['v']
    if ch=='S2': return {xs[0]:1+v['u1'],zs[0]:1-v['a1']*v['u1'],xs[1]:v['x'],xs[2]:v['x'],zs[1]:v['z'],zs[2]:v['z']}, v['u1']
    if ch=='S1q': return {xs[0]:1/v['v'],xs[1]:1+v['u'],xs[2]:1+v['u'],zs[0]:v['z1'],zs[1]:1-v['a']*v['u'],zs[2]:1-v['a']*v['u']}, v['v']*v['u']**2
    if ch=='S2q': return {xs[0]:1+v['u1'],zs[0]:1-v['a1']*v['u1'],xs[1]:1+v['u'],xs[2]:1+v['u'],zs[1]:1-v['a']*v['u'],zs[2]:1-v['a']*v['u']}, v['u1']*v['u']**2
    raise SystemExit('unknown chart')
RNG={'v':(0,1),'x':(1,4),'z1':(0,1),'z':(0,1),'u1':(0,3),'a1':(0,1),'u':(0,1),'a':(0,1)}
sdd=[S[(0,1,1)],S[(1,0,1)],S[(1,1,0)]]; cdd=[S[(2,1,1)],S[(1,2,1)],S[(1,1,2)]]; spcc=[S[(0,2,2)],S[(2,0,2)],S[(2,2,0)]]; D=S[(1,1,1)]
rat={'A':(S[(0,0,0)]*D**2,sdd[0]*sdd[1]*sdd[2]),'C':(S[(2,2,2)]*D**2,cdd[0]*cdd[1]*cdd[2])}
for p in range(3):
    q=[0,1,2]; q.remove(p); rat['B%d'%(p+1)]=(spcc[p]*D**2,sdd[p]*cdd[q[0]]*cdd[q[1]])
n=0
for t in range(NP):
    P=[rq(*RNG[str(s)]) for s in V]
    sub,fac=armvals(P); pt=dict(zip(V,P))
    for k in ['A','B1','B2','B3','C']:
        m=rat[k][0].subs(sub)/rat[k][1].subs(sub)
        Gv=d['G'][k].subs(pt); Dv=d['D'][k].subs(pt)
        assert Dv>0, (k,P)
        assert sp.simplify(m-(1+fac*Gv/Dv))==0, (k,P)
        n+=1
print('check_desing %s: %d identities m_k = 1 + fac*G_k/D_k exact at %d random rational points, all D_k>0'%(ch,n,NP))
