"""固定两份格的体积和时，比较两种有限场网格的平衡概率。"""
from fractions import Fraction as Q

from flint import arb, ctx


def verify():
    ctx.prec = 192
    shapes = (Q(7679,2), Q(12803,4))
    assert [1/(2*a+1) for a in shapes] == [Q(1,7680),Q(2,12805)]
    probabilities = []
    for a in shapes:
        value = arb(a.numerator)/a.denominator
        probabilities.append((arb(1)/6400).beta_lower(arb(1)/2,value,regularized=True))
    shared, independent = probabilities
    assert arb(".72665021") < shared < arb(".72665022")
    assert arb(".68274620") < independent < arb(".68274621")
    assert shared-independent > arb(".043904")
    print("固定体积和，偏差不超过其 1/80 的两种概率",shared.str(11),independent.str(11))


if __name__ == "__main__":
    verify()
