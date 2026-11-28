"""任意有限联合标记的齐次方差下界、以及消去所有非零动量方差的相关构造。"""
from pathlib import Path
from itertools import permutations
from runpy import run_path

import sympy as sp

folder=Path(__file__).parent
source=run_path(str(folder/"ch39-regge-bernoulli-static-pole.py"))
symmetry=run_path(str(folder/"ch39-regge-ten-reflection-sources.py"))


def verify():
    stars, weights=source["deficit_rows"](level_fn=int.bit_count)
    types=(sp.Integer(25),sp.Rational(100,3))
    active=({(1,6):-1,(2,9):-1,(1,10):1,(2,5):1},{(4,8):1,(8,4):-1})
    a=4-2*sp.sqrt(3)
    for weight,expected,count,pattern in zip(types,(3,-3*sp.sqrt(3)),(30,20),active):
        faces={f for f in weights if weights[f]==weight}
        assert len(faces)==count and set(pattern)<=faces
        for f in faces:
            entry=sum(v for (i,_),v in stars[f].items() if (i+1).bit_count() in (1,4))
            assert sp.simplify(entry*sp.sqrt(weight)-expected)==0
        for edge in range(15):
            residual=sum(sign*v*sp.I**e for f,sign in pattern.items()
                         for (i,e),v in stars[f].items() if i==edge)
            assert sp.simplify(residual)==0
    assert sp.simplify(30*a-20*sp.sqrt(3)*(1-a))==0

    def vector(mask):
        return sp.Matrix([(mask>>j)&1 for j in range(4)])
    def triangle(face):
        left,right=face
        return (sp.zeros(4,1),vector(left),vector(left+right))
    shape=symmetry["shape"]
    steps=symmetry["steps"]
    lookup={shape(triangle(f)):f for f in stars}
    assert len(lookup)==50
    for weight,pattern in zip(types,active):
        seed=triangle(next(iter(pattern)))
        reached=set()
        for perm in permutations(range(5)):
            matrix=sp.Matrix.hstack(*(steps[i] for i in perm[:4]))
            reached.add(lookup[shape([matrix*v for v in seed])])
        assert reached=={f for f in weights if weights[f]==weight}
    print("两类面齐次角亏导数为 3 与 -3√3；四面、两面整数关系在交错角点湮灭全部十五边")


if __name__=="__main__":
    verify()
