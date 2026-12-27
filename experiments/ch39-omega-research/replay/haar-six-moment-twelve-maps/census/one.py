"""Exact census for ONE added label: U + {g}. Does any small integer ray g admit real address weights realising the Haar sixth moment?
usage: python3 one.py bound      bound 5: 6928 rays, none with a law, about 15 s.  A finite census, not a general statement."""
import sys, time
import os
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'census.py'), encoding='utf-8').read().split('# 1. controls')[0]
exec(src)
bound = int(sys.argv[1]) if len(sys.argv) > 1 else 5
R = rays_upto(bound)
t0 = time.time(); found = []
for g in R:
    if feasible(g, g)[0]:
        found.append(g)
print('bound', bound, 'rays', len(R), '| one added label with a law:', len(found), found[:20], '| secs', int(time.time() - t0))
# control: the two-label example of the book must be accepted by the same routine
ctl = feasible((1, 1, 0, 0), (1, 0, 1, 0))[0]; print('control two labels (1+i, 1+j):', ctl)
good = ctl and not found
print('RESULT:', 'as stated' if good else 'FAILED'); sys.exit(0 if good else 1)
