from fractions import Fraction as Q
from math import comb
import sympy as s
# literal 8 labels 0..7, canonical support
E = (7, 11, 19, 35, 67, 131, 28, 224)
x = s.Symbol('x')
b=(1-6*x)/2
# use literal masks so grouping formula does not have to be trusted
p=[x]*6+[b]*2
terms={}
for m in range(1,256):
    ix=tuple(i for i,e in enumerate(E) if e&m)
    terms[ix]=terms.get(ix,0)+(-1)**(m.bit_count()+1)
f=s.factor(sum(c/s.Add(*(p[i] for i in ix)) for ix,c in terms.items() if c))
N=3456*x**6-6408*x**5+2280*x**4-1064*x**3+227*x**2-4*x+1
D=6*x*(x-1)*(2*x-1)*(3*x-1)*(4*x-1)*(6*x+1)
assert s.cancel(f-N/D)==0
P=s.expand(5*N-27*D)
assert P==5-182*x+1783*x**2-1270*x**3-14520*x**4+12672*x**5-6048*x**6
p=[int(P.coeff(x,j)) for j in range(7)]
def coeff(a,b):
    # expansion on t in [0,1] followed by power-to-Bernstein change of basis
    q=[sum(Q(p[i])*comb(i,j)*a**(i-j)*(b-a)**j for i in range(j,7)) for j in range(7)]
    return [sum(q[j]*Q(comb(k,j),comb(6,j)) for j in range(k+1)) for k in range(7)]
mins=[min(coeff(Q(i,36),Q(i+1,36))) for i in range(6)]
assert mins==[Q(3236345,2519424),Q(835,19683),Q(6037,314928),Q(955,1152),Q(59800,19683),Q(14921105,2519424)]
assert min(mins)>0
# relabelled competitor: isolated 123, triple 456, and 478/578/678
w=[(7,Q(17,50)),(56,Q(3,10)),(200,Q(3,25)),(208,Q(3,25)),(224,Q(3,25))]
assert sum(p for _,p in w)==1
assert all(e.bit_count()==3 for e,_ in w)
assert all(any(e&(1<<i) and p>0 for e,p in w) for i in range(8))
value=sum(Q((-1)**(m.bit_count()+1))/sum(p for e,p in w if e&m) for m in range(1,256))
assert value==Q(2390335,447678)
assert Q(27,5)-value==Q(135631,2238390)>0
print('PASS literal 255 canonical masks; exact rational identity; 42 positive Bernstein coefficients')
print('Bernstein minima',mins)
print('PASS literal 255 competitor masks, expectation',value,'strict gap',Q(27,5)-value)
