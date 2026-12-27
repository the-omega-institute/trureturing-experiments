# assembles the data of the certificate run in ../check/ and writes the numbers of the note to numbers.json
import glob, math, os, re, subprocess, sys
import numpy as np
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; C=D+'check/'; W=D+'cert3/'
logs=sorted(glob.glob(W+'run/log_*.txt'),key=lambda f:int(re.search(r'log_(\d+)',f).group(1))); rows=[]
for f in logs:
    l=open(f).readline().strip(); w=l.replace('..',' ').split(); g=lambda k:float(w[w.index(k)+1]); rows.append(dict(i0=int(w[1]),nb=int(w[4]),nxt=int(w[6]),leaves=g('leaves'),mass=g('mass'),trials=g('trials'),acc=int(g('accepted')),viol=int(g('violations')),top=g('ratio'),line=l))
assert rows[0]['i0']==0 and all(a['nxt']==b['i0'] for a,b in zip(rows,rows[1:])), 'gap'
done=rows[-1]['nxt']==rows[0]['nb']; print('slices',len(rows),'complete',done)
if not done and '--partial' not in sys.argv: sys.exit(1)
open(C+'cert_run.txt','w').write('\n'.join(r['line'] for r in rows)+'\n')
files=[W+'run/acc_%d_%d.f64'%(r['i0'],r['nxt']) for r in rows]; B=np.concatenate([np.fromfile(f).reshape(-1,10) for f in files]); assert len(B)==sum(r['acc'] for r in rows); B.tofile(C+'base_points.f64')
out=subprocess.run([W+'bin/pairs','1.5','24','16','20261228','5e-11','5e-11']+files,env=dict(os.environ,XOUT=C+'xbar.f64'),capture_output=True,text=True).stdout; print(out); open(C+'pairs_out.txt','w').write(out)
subprocess.run([W+'bin/lwcmp','1.5',C+'base_points.f64',C+'logw0.f64'],check=True)
f=lambda p:float(re.search(p,out).group(1)); A=len(B); N=int(re.search(r'pairs (\d+)',out).group(1)); ex=f(r'mean X ([\d.e+-]+)'); m2=re.search(r'log B0 : estimate ([\d.]+) , upper bound ([\d.]+)',out); lx=re.search(r'log E X : estimate (-[\d.]+) , upper bound (-[\d.]+)',out); li=re.search(r'log I : estimate ([\d.]+) , upper bound ([\d.]+) ; 128 log I <= ([\d.]+)',out)
fl=lambda x,k: math.floor(x*10**k)/10**k; ce=lambda x,k: math.ceil(x*10**k)/10**k
U=ce(float(li.group(3)),1); g=fl(1718.28-U,1); a=43.81495*1.5; ET=fl(g/a,2); ET3=fl(((g/a)**3-27*math.exp(-3-g)/a**3),1); G1=fl(g-a,1); mass=sum(r['mass'] for r in rows); leaves=int(sum(r['leaves'] for r in rows)); tr=sum(r['trials'] for r in rows); top=max(r['top'] for r in rows); LIU=ce(float(li.group(2)),3)
v={'G':'%.1f'%g,'ET':'%.2f'%ET,'ET3':'%.1f'%ET3,'G1':'%.1f'%G1,'U':'%.1f'%U,'EX':'%.2f\\times10^{-3}'%(ex*1e3),'LEX':lx.group(1)[:-2],'LOSS':'%.1f'%math.log(mass*24/A),'LEAVES':'$%d$'%leaves,'TRIALS':'$%.2f\\times10^{%d}$'%(tr/10**int(math.log10(tr)),int(math.log10(tr))),'ACC':'$%d$'%A,'MAXR':'%.2f'%top,'LB':m2.group(1)[:-1],'LBU':'%.3f'%ce(float(m2.group(2)),3),'PAIRS':'$%d$'%N,'EXFULL':'%.3f\\times10^{-3}'%(ex*1e3),'LX':lx.group(1)[:-1],'LXU':'%.3f'%(ce(float(lx.group(2)),3)),'LI':li.group(1)[:-2],'LIU':'%.3f'%LIU,'MARG':'%.2f'%fl(13.4175-LIU,2)}
print(v); import json; json.dump(v,open(W+'numbers.json','w'),indent=1)
