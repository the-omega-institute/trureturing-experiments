from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
import json

ctx=run_path(str(Path(__file__).with_name("flat-product-phase-pathwise-capacity.py")))
A,B=ctx["A"],ctx["B"]
r=F("52.36218270036")/10**6
a,b,n=A-r,B+r,1-A-B
budget_checks=0
for length in range(8):
    for steps in product((-1,0,1),repeat=length):
        k=0
        common=left=right=F(1)
        for move in steps:
            if move:
                common*=a if move*k<0 else b
                left*=b if move>0 else a
                right*=a if move>0 else b
            else:
                common*=n
                left*=n
                right*=n
            k+=move
            assert common==min(left,right)
            assert common==left*(b/a)**max(0,-k)
            assert common==right*(b/a)**max(0,k)
            budget_checks+=1
assert budget_checks==21324
theta=F(11,10)
beta=F(9,10)
end_cells=[(F(1,2),F(1,9)),(F(1),F(2,3)),(F(3,2),F(2,9))]
scores=[F(5,6),F(1),F(25,24)]
suffix=ctx["suffix_values"](scores,end_cells,theta,beta)
direct=[]
for l in scores:
    row=[]
    for u in scores:
        knots=sorted({F(0),theta,*[min(theta,l*v) for v,_ in end_cells],
                                  *[min(theta,u*v) for v,_ in end_cells]})
        val=F(0)
        for start,end in zip(knots,knots[1:]):
            t=(start+end)/2
            removed=sum(p for v,p in end_cells if l*v>t)+sum(p for v,p in end_cells if u*v>t)
            val+=(end-start)*max(F(0),beta-removed)
        row.append(int(val*ctx["GRID"]))
    direct.append(row)
assert direct==suffix
print(json.dumps({"budget_prefix_checks":budget_checks,"suffix_cells_crosschecked":9}))
