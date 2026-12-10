"""Selected native nodes checked by independent scalar and polynomial evaluators."""
from pathlib import Path
import importlib.util,hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def load(name,p):
    s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ctx.prec=1536;start=time.perf_counter()
    inp=json.loads((ROOT/'r519/input.json').read_text());N=2**400+1
    f=load('node_flat',ROOT/'r501/flattened_laplace.py');s=load('node_scalar',ROOT/'r501/review/scalar_flatten.py')
    a=arb(int(inp['a_num']))/int(inp['a_den']);A,S=int(inp['A']),int(inp['S'])
    ev=f.Evaluator(N,A,S);rows=[];count=0
    for j in (-25000,-24800,-24601):
        t=(arb(j)/90).exp();p=t**3*f.extract(ev.flattened(t),a)/2
        q=t**3*s.scalar(A,S,N,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())/2
        assert p.overlaps(q);count+=1
        rows.append({'j':j,'flattened':p.str(150,more=True),'independent_scalar':q.str(150,more=True),'overlap':True})
    out={'scope':'selected native arithmetic cross-checks, not second full acquisition or Lean',
         'program_sha256':sha(Path(__file__)),'flat_sha256':sha(ROOT/'r501/flattened_laplace.py'),
         'scalar_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),'input_sha256':sha(ROOT/'r519/input.json'),
         'K_bits':400,'bits':1536,'rows':rows,'assertions':count,'seconds':time.perf_counter()-start}
    (HERE/'selected_nodes.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
