"""Small statements of the reviewed note not covered elsewhere: signs of N, Pi, Theta, Phi under the four maps; the degree bound 84 and the generic ranks on the eight lines."""
from q190 import *
from a4_maps_lib import rD
R = Report(); a, b, c, d = G
Pi = (a**2 - b**2)*(a**2 - c**2)*(b**2 - d**2)*(c**2 - d**2); Th = (b**2 - c**2)*(a**2 - d**2); Ph = a*b - a*c + b*d + c*d
MAP = {'sigma': sigma, 'tau': lambda g: (g[0], -g[1], -g[2], g[3]), 'rho': lambda g: mul(g, I), 'kappa': lambda g: mul(g, K)}
sg = lambda e, f: 1 if compose(e, f(G)) == e else (-1 if compose(e, f(G)) == -e else 0)
tb = {w: tuple(sg(e, f) for e in (NN, Pi, Th, Ph)) for w, f in MAP.items()}; R('signs of (N, Pi, Theta, Phi): Phi keeps up to sign under sigma, tau, kappa only', all(t[0] == 1 and t[1] and t[2] for t in tb.values()) and [bool(tb[w][3]) for w in ('sigma', 'tau', 'rho', 'kappa')] == [True, True, False, True], tb)
R('columns of D: degree 6 for L_g, L_h, degree 12 for psi, so a 13 x 13 minor has degree at most 6*6 + 6*6 + 12 = 84', all(e == 0 or {sum(m) for m in pdict(lift(e))} == {6} for Z in (unit(0, 1), unit(2, 0)) for e in Lz(G, Z)) and all(e == 0 or {sum(m) for m in pdict(lift(e))} == {12} for e in Lz(mul(G, conj(sigma(G))), ID3)))
L = {'b=c=0': (lambda x: (1, 0, 0, x), 11), 'a=d=0': (lambda x: (0, 1, x, 0), 11), 'b=c,d=0': (lambda x: (1, x, x, 0), 6), 'a=0,b=-c': (lambda x: (0, 1, -1, x), 6), 'c=0,d=a': (lambda x: (1, x, 0, 1), 7), 'b=0,d=-a': (lambda x: (1, 0, x, -1), 7), 'c=0,d=-a': (lambda x: (1, x, 0, -1), 12), 'b=0,d=a': (lambda x: (1, 0, x, 1), 12)}
got = {k: max(rD(f(x), sigma(f(x))) for x in range(-42, 43)) for k, (f, r) in L.items()}; R('largest rank D at 85 parameters of each line (more than the degree 84, so this is the generic rank and an upper bound on the whole line)', all(got[k] == L[k][1] for k in L), got)
R('one integer point of rank 13 off the strata, and rank 12 on each plane', rD((1, 2, 3, 5), sigma((1, 2, 3, 5))) == 13 and all(rD(g, sigma(g)) == 12 for g in ((2, 2, 5, -3), (2, -2, 5, -3), (2, 5, 2, 7), (2, 5, -2, 7), (2, 3, 5, 3), (2, 3, 5, -3), (2, 3, 5, 5), (2, 3, 5, -5))))
R.end()
