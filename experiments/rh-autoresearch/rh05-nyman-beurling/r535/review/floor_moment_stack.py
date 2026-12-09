"""Explicit-stack evaluation of the degree-three layer-exchange recurrence."""
from fractions import Fraction as F
from math import comb
from euler_review import fp, FAUL

memo={}
def rule(key):
    p,r,n,a,b,m=key
    if n==0:return F(0),[]
    if r==0:return fp(p,n),[]
    qa,a0=divmod(a,m);qb,b0=divmod(b,m)
    if qa or qb:
        deps=[]
        for j in range(r+1):
            for ell in range(r-j+1):
                w=r-j-ell
                coef=comb(r,j)*comb(r-j,ell)*qa**ell*qb**w
                if coef:deps.append((F(coef),(p+ell,j,n,a0,b0,m)))
        return F(0),deps
    if a==0:return F(0),[]
    y=(a*(n-1)+b)//m
    if y==0:return F(0),[]
    deps=[]
    for i in range(r):
        for d,coef in FAUL[p].items():
            deps.append((-comb(r,i)*coef,(i,d,y,m,m+a-1-b,a)))
    return fp(p,n)*y**r,deps

def moment_stack(p,r,n,a,b,m):
    root=(p,r,n,a,b,m)
    stack=[(root,None)]
    while stack:
        key,saved=stack[-1]
        if key in memo:
            stack.pop();continue
        if saved is None:
            constant,deps=rule(key)
            stack[-1]=(key,(constant,deps))
        else:constant,deps=saved
        missing=next((child for coef,child in deps if child not in memo),None)
        if missing is not None:
            stack.append((missing,None));continue
        memo[key]=constant+sum(coef*memo[child] for coef,child in deps)
        stack.pop()
    return memo[root]

if __name__=='__main__':
    import json
    from pathlib import Path
    from euler_review import moment
    checks=0
    for n in range(8):
      for m in range(1,9):
       for a in (-2,0,1,3,13):
        for b in (-1,0,3,15):
         for p in range(4):
          for r in range(4-p):
           assert moment_stack(p,r,n,a,b,m)==moment(p,r,n,a,b,m)
           checks+=1
    result={'exact_stack_vs_recursive_assertions':checks,'scope':'Same degree-three recurrence evaluated by independent recursion and explicit dependency stack; no universal Lean proof.'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
