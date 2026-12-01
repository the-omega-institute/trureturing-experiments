"""Certify all aligned native first derivatives at the quotient's joined endpoint."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


def verify():
    base = Path(__file__).resolve().parent
    ops = run_path(str(base/"six-native-order-response.py"))
    gate = run_path(str(base/"native-axis-frame.py"))["gate"]
    units, mul = ops["H"], ops["mul"]
    center, cosine, imaginary_axis = (0,1,1,0), (0,-1,1,0), (0,0,1,0)
    forward, reverse = (1,0,0,1), (1,0,0,-1)
    images = Counter()
    for left, right in product(units,repeat=2):
        def act(v):
            return mul(mul(left,v),ops["conjugate"](right))
        if act(imaginary_axis)==imaginary_axis and act(forward)==reverse:
            images[act(cosine)] += 1
    assert images == Counter({center:2})
    assert tuple(gate(65,gate(1,v)) for v in (center,cosine,forward)) == (cosine,center,reverse)
    print("one of 288 native transformations aligns the vertex and the forward tangents")
    print("aligned chronological word (1,65); cosine and center interchanged")


if __name__ == "__main__":
    verify()
