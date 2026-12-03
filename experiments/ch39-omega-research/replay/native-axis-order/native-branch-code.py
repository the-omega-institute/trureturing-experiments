"""Exact depth-three inversion of the two native ambiguity branches (Singular and SymPy)."""
from itertools import combinations,product
from pathlib import Path
import runpy
import subprocess
import sympy as sp

model=runpy.run_path(str(Path(__file__).with_name("fixed-ray-windows.py")))
coords, rotation, norm = (model[name] for name in ("coords","rotation","norm"))
axial=[model["frame"](e) for e in model["events"]]
corners=[(1,i,j) for i,j in product((1,-1),repeat=2)]
diagonal=[tuple(tuple(sign*a*b for b in t) for a in s) for s,t,sign in product(corners,corners,(1,-1))]
frames=axial+diagonal
forms=list(model["forms"])
for frame in diagonal:
    forms.append(sp.expand(sum(frame[i][j]*rotation[i,j] for i,j in product(range(3),repeat=2))-norm))

def triples():
    lookup={frame:i for i,frame in enumerate(frames)}
    actions=[[lookup[model["image"](frame,g)] for frame in frames] for g in range(5)]
    remaining={(a,b,d) for a,b in combinations(range(48),2) if model["distinct"]((a,b)) for d in range(48,80)}
    assert len(remaining)==27648
    representatives=[]
    while remaining:
        rep=min(remaining)
        orbit,pending={rep},[rep]
        while pending:
            entry=pending.pop()
            for action in actions:
                other=tuple(sorted(action[i] for i in entry))
                if other not in orbit:
                    pending.append(other)
                    orbit.add(other)
        assert orbit<=remaining
        remaining-=orbit
        representatives.append(rep)
    assert len(representatives)==34
    return representatives

def numerator(q):
    assign=dict(zip(coords,q))
    axial_hits=sum(1 for form in forms[:48] if form.subs(assign)==0)
    matrix=rotation.subs(assign)
    norm2=norm.subs(assign)
    diagonal_hits=0
    for s,t in product(corners,repeat=2):
        value=(sp.Matrix(s).T*matrix*sp.Matrix(t))[0]
        diagonal_hits+=int(abs(value) in (norm2,3*norm2))
    return axial_hits,diagonal_hits

def excluded(rep,chart):
    assignment={coords[j]:0 for j in range(chart)}|{coords[chart]:1}
    variables=','.join(map(str,coords[chart+1:]))
    f=','.join(str(sp.expand(form.subs(assignment))).replace('**','^') for form in forms)
    eq=','.join(f"F[{i+1}]" for i in rep)
    source=f"""
LIB "elim.lib";
ring R=0,({variables}),dp;
option(redSB);
ideal F={f};
ideal I={eq};
ideal G=std(I);
poly e0=1; poly e1=0; poly e2=0; poly e3=0;
poly v;
for (int i=49;i<=80;i++) {{
  v=reduce(F[i],G);
  e3=reduce(v*e3+e2,G); e2=reduce(v*e2+e1,G);
  e1=reduce(v*e1+e0,G); e0=reduce(v*e0,G);
}}
ideal L=std(I+ideal(e0,e1,e2,e3));
poly other=1;
for (int j=1;j<=48;j++) {{
  if(j!={rep[0]+1} && j!={rep[1]+1}) {{other=reduce(other*reduce(F[j],L),L);}}
}}
ideal answer=std(sat(L,ideal(other)));
print(reduce(1,answer));
quit;
"""
    r=subprocess.run(["Singular","-q"],input=source,text=True,capture_output=True,check=True)
    if r.stderr or r.stdout.strip()!="0":
        raise RuntimeError((rep,chart,r.stdout,r.stderr))

if __name__=="__main__":
    for rep in triples():
        for chart in range(3):
            excluded(rep,chart)
    assert numerator((0,0,0,1))==(24,16)
    witnesses=[(0,1,1,3),(0,1,2,4),(1,2,3,9),(0,1,1,4)]
    assert [numerator(q) for q in witnesses]==[(0,0),(0,2),(1,0),(0,1)]
    candidates={(k,j) for k in (0,1,2) for j in range(9)}|{(6,j) for j in range(7,17)}|{(8,0),(24,16)}
    collisions=[(a,b) for a,b in combinations(sorted(candidates),2) if 2*a[0]+3*a[1]==2*b[0]+3*b[1]]
    # The loose interval 7..16 for K=6 gives extra self-class values but no extra collision across classes.
    assert collisions==[((2,4),(8,0))],collisions
    print("34 symmetry classes, 102 chart eliminations; fourth chart separately checked")
    print("depth-three code is injective on realizable pairs; depth-one and depth-two collisions verified")
