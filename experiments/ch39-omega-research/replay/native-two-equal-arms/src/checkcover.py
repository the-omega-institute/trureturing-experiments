"""Coverage check for Theorem D and Theorem C' (README section 6).  Reads RESULT lines from the given files and
checks that passed pieces cover
  (1) Lemma 6, two equal short arms: chart S2q box [0,3/8]x[0,1]x[0,1/4]x[0,1] and chart S1q box
      [0,8/11]x[0,1/4]x[0,1]x[0,1], both accepted without infeasibility tests (I_K = I_LP = 0);
  (2) the middle region x in [5/4,15/4]: for every x-slice of width 1/4, chart S2 with u1 in [0,11/4],
      a1, z in [0,1], and chart S1 pieces (z1, z in [0,1]) whose v-ranges cover [0,4/5];
  (3) Theorem C': outer slices covering x2 in [15/4,9/2] and far pieces covering x3 in [1,11].
A chart piece counts only if ok=True, vol=1.0 and skip_T1=0 (no box delegated to another theorem) and its box
contains the required box; an outer or far piece counts if ok=True.  Exit status 0 iff everything is covered."""
import re, sys, ast
from fractions import Fraction as F
mid=[]; outer=[]; far=[]
for fn in sys.argv[1:]:
    src=fn.split('/')[-1]
    for l in open(fn):
        m=re.match(r"RESULT mid3 (S1|S2|S1q|S2q) box=(\[.*?\]) ok=(\S+) (\{.*?\}) cells=",l)
        if m:
            ch,box,ok,st=m.groups()
            box=[(F(a),F(b)) for a,b in ast.literal_eval(box)]
            num=lambda k: float(re.search(r"'%s': ([0-9.e+-]+)"%k,st).group(1))
            good=ok=='True' and num('vol')==1.0 and num('skip_T1')==0
            mid.append((src,ch,box,good,num('I_K')==0 and num('I_LP')==0))
            continue
        m=re.match(r"RESULT outer2 x2 in \[(\S+),(\S+)\] ok=(\S+)",l)
        if m: outer.append((src,F(m.group(1)),F(m.group(2)),m.group(3)=='True')); continue
        m=re.match(r"RESULT far x2>=9/2 x3 in \[(\S+),(\S+)\] ok=(\S+)",l)
        if m: far.append((src,F(m.group(1)),F(m.group(2)),m.group(3)=='True'))
def piece(ch,need,nofeas=False):
    """a passed piece of chart ch whose box contains need; returns its source file or None"""
    for src,c,box,good,nf in mid:
        if c==ch and good and (nf or not nofeas) and all(b[0]<=n[0] and n[1]<=b[1] for b,n in zip(box,need)): return src
    return None
def chain(ivs,lo,hi):
    """does the union of the closed intervals ivs (with sources) cover [lo,hi]?  returns (ok, sources used)"""
    t=lo; used=[]
    for a,b,src in sorted(ivs):
        if a<=t<b: t=b; used.append(src)
    return t>=hi, used
allok=True
print('(1) two equal short arms, x <= 5/4 (no feasibility used)')
for ch,need in [('S2q',[(0,F(3,8)),(0,1),(0,F(1,4)),(0,1)]),('S1q',[(0,F(8,11)),(0,F(1,4)),(0,1),(0,1)])]:
    s=piece(ch,need,nofeas=True); allok&=bool(s)
    print('  %-4s %-5s %s'%(ch,'ok' if s else 'MISS',s or ''))
print('(2) middle region x in [5/4,15/4]')
print('  x-slice      S2 (arm 1 smallest)          S1 (arm 1 largest, v=1/x1 in [0,4/5])')
x=F(5,4)
while x<F(15,4):
    XL,XH=x,x+F(1,4)
    s2=piece('S2',[(0,F(11,4)),(0,1),(XL,XH),(0,1)])
    ivs=[(box[0][0],box[0][1],src) for src,c,box,good,nf in mid
         if c=='S1' and good and box[1][0]<=XL and XH<=box[1][1] and box[2]==(0,1) and box[3]==(0,1)]
    s1ok,used=chain(ivs,F(0),F(4,5))
    allok&=bool(s2) and s1ok
    print('  [%s,%s]%s %-5s %-24s %-5s %s'%(XL,XH,' '*(10-len('[%s,%s]'%(XL,XH))),'ok' if s2 else 'MISS',s2 or '','ok' if s1ok else 'MISS',' '.join(sorted(set(used)))))
    x=XH
print("(3) Theorem C': x_(2) >= 15/4 infeasible")
ok3,used=chain([(a,b,src) for src,a,b,good in outer if good],F(15,4),F(9,2)); allok&=ok3
print('  outer x2 in [15/4,9/2]          %-5s %s'%('ok' if ok3 else 'MISS',' '.join(sorted(set(used)))))
ok4,used=chain([(a,b,src) for src,a,b,good in far if good],F(1),F(11)); allok&=ok4
print('  far x2 >= 9/2, x3 in [1,11]     %-5s %s'%('ok' if ok4 else 'MISS',' '.join(sorted(set(used)))))
print('  far x2 >= 9/2, x3 >= 11         by Lemma 5 (README section 4.1)')
print('ALL COVERED' if allok else 'NOT ALL COVERED')
sys.exit(0 if allok else 1)
