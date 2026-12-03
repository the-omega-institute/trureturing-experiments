"""Copy every marked edge transport of the rank-five flux frame by a traceless tube current."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import json


def certificate():
    model=run_path(str(Path(__file__).with_name("ch39-five-step-orientation-loop.py")))
    steps,pairs=model["STEPS"],tuple(combinations(range(4),2))
    frame=model["split_frame"](model["SHORT"],model["LONG"])
    def edge(f,p,v,n):
        end=[(x+a)%n for x,a in zip(p,v)]
        wrap=[(x+a)//n for x,a in zip(p,v)]
        val=sum(w*(F((2*p[i]+v[i])*v[j],2*n*n)-F(wrap[i]*end[j],n))
                for w,(i,j) in zip(f,pairs))
        return val%1
    result={}
    for n in (2,3,4):
        logs={}
        norm_sum=F(0)
        for point,index in product(product(range(n),repeat=4),range(5)):
            phases=[edge(f,point,steps[index],n) for f in frame]
            first=[(x+F(1,2))%1-F(1,2) for x in phases[:4]]
            row=(*first,-sum(first))
            assert sum(row)==0 and all((x-y)%1==0 for x,y in zip(row,phases))
            cost=sum(x*x for x in row)
            assert cost<=5
            norm_sum+=cost
            logs[point,index]=row
        def word_holonomy(word):
            point=(0,0,0,0)
            total=[F(0)]*5
            for index,direction in word:
                dest=tuple((x+direction*v)%n for x,v in zip(point,steps[index]))
                base=point if direction==1 else dest
                total=[a+direction*b for a,b in zip(total,logs[base,index])]
                point=dest
            assert point==(0,0,0,0)
            return [x%1 for x in total]
        for pair_index,(i,j) in enumerate(pairs):
            assert word_holonomy(((i,1),(j,1),(i,-1),(j,-1)))==[F(f[pair_index],n*n)%1 for f in frame]
        pentagon=word_holonomy([(i,1) for i in range(5)])
        assert pentagon==[F(sum(f),2*n*n)%1 for f in frame]
        result[n]=dict(oriented_edges=len(logs),sum_square_turns=str(norm_sum),
                       energy_per_tube_radius_upper=str(512*32*n*norm_sum),
                       pentagon_turns=[str(x) for x in pentagon])
    return dict(original_split_index=3,trivial_smooth_copy_index=0,
                energy_unit="integral of the sum of squared Chern-normalized curvatures",
                tube_axis_support_length="1/(32*N)",examples=result)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
