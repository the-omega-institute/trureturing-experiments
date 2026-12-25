"""Compare the RESULT lines of a new run with recorded ones (README section 9).  For every RESULT line in NEW the
recorded line of the same kind and box is looked up in the REC files and every field is compared except the run
time, the number of newly computed cells and the sha list.  ok, vol and all integer counts must agree (exit
status 1 otherwise).  The minimum certified margins are reported with their relative difference: they are lower
bounds computed from the cell constants and may differ in the last digits when the cached constants were
computed differently (for example at another precision); every such value is a rigorous bound.
Usage: python3 cmpresult.py NEW REC [REC ...]"""
import re, sys, ast
def parse(line):
    m=re.match(r"RESULT (mid3 \S+ box=\[.*?\]|outer2 x2 in \[\S+\]|far x2>=9/2 x3 in \[\S+\]) ok=(\S+) (\{.*?\})( cells=(\{.*?\}))? ([0-9.]+)s",line)
    if not m: return None
    key,ok,st,_,cells,t=m.groups()
    st=ast.literal_eval(re.sub(r"(\[[^\]]*?\+/-[^\]]*\])",r"'\1'",st))
    if cells:
        c=ast.literal_eval(cells); st['cells.fail']=c['fail']; st['cells.R']=c['R']; st['cells.new (not compared)']=c['new']
    st['ok']=ok
    return key,st,float(t)
def ball_center(s): return float(s.strip('[]').split('+/-')[0])
rec={}
for fn in sys.argv[2:]:
    for l in open(fn):
        p=parse(l)
        if p: rec[p[0]]=p
bad=0; n=0
for l in open(sys.argv[1]):
    p=parse(l)
    if not p: continue
    key,st,t=p; n+=1
    if key not in rec: print('no recorded line for',key); bad+=1; continue
    _,st0,t0=rec[key]
    print(key)
    for k in st:
        if k=='cells.new (not compared)':
            print('   %-24s new %s, recorded %s'%(k,st[k],st0.get(k))); continue
        a,b=st[k],st0.get(k)
        if isinstance(a,str) and '+/-' in a:
            if a==b: print('   %-24s same  %s'%(k,a))
            else:
                ra=ball_center(a); rb=ball_center(b) if isinstance(b,str) else float('nan')
                print('   %-24s differs: new %s, recorded %s, relative difference %.2e'%(k,a,b,abs(ra-rb)/abs(rb)))
        elif a==b: print('   %-24s same  %s'%(k,a))
        else: print('   %-24s DIFFERS: new %s, recorded %s'%(k,a,b)); bad+=1
    print('   %-24s new %.1f s, recorded %.1f s'%('time (not compared)',t,t0))
print('compared %d line(s): %s'%(n,'counts agree' if n and not bad else 'MISMATCH'))
sys.exit(0 if n and not bad else 1)
