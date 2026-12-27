"""Second reading: the signed laws of the two examples as weights on address rays (exact closed form)."""
from fractions import Fraction as Fr
from base import *
from closed_form import coset_weights
def law_on_rays(gs, es):
    c = coset_weights(gs, es); mu = {}
    def put(C, w):
        for r in C: mu[r] = mu.get(r, Fr(0)) + w / 4
    for j in range(3): put([ray(qmul(HP[j], k)) for k in KLEIN], c['m'][j])
    for x in range(3):
        for m, w in c['b'][x].items():
            C = [ray(qmul(qmul((gs[x][0], gs[x][1], 0, 0), HP[m]), k)) for k in KLEIN]
            put(C, w); put([ray(qbar(r)) for r in C], w)
    return mu
def signed_law(name):
    return law_on_rays(*{'13-10-10': ([(12, 5), (4, 3), (4, -3)], (0, 1, 2)), '5-10-26': ([(4, 3), (4, -3), (12, 5)], (0, 1, 2))}[name])
