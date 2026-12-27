"""Three added rational labels: exact scans of structured families (same exact rank test as triples.py).
Why these families.  A label x contributes the address lines x*conj(u) and u*conj(x), u in the eight old labels; as
rotations these are 8 of the 12 elements of the left coset xT and of the right coset T x^-1 (T the tetrahedral
group), the four missing ones being xK and K x^-1 (K the four-group).  Two labels g, g*tau with tau an old label
complete each other: together they give all of gT and all of T g^-1.  The known four rational labels
g, g h, g^-1, g^-1 h are two such pairs, and their law is uniform on T, gT and g^-1 T.
 F0  two labels {g, g tau}                      g: orbit representatives, denominator <= D0;  tau: the 8 old labels
 F1  three labels {g, g tau, t}                 g: a list of representatives;  t: rational rays of denominator <= D2
                                                and words in g and the Hurwitz lines
 F2  three labels {g, g^-1, t}                  same g and t
usage: python3 families.py F0 D0 | F1 D1 D2 [first last] | F2 D1 D2 [first last]"""
import sys, time
from triples import mul, conj, ray, OLD, law, law3, addresses, rational_rays, MAPS, act, OLDADDR

def nsq(r): return sum(x*x for x in r)
def reps_of(R):
    seen = set(); reps = []
    for r in R:
        if r in seen: continue
        seen |= {act(m, r) for m in MAPS}; reps.append(r)
    return reps
HUR = sorted(OLDADDR)                                  # the 12 Hurwitz lines
def words(g):
    """rays tau1 g^a tau2 (a = +-1, +-2) and tau1 g^a tau2 g^b tau3 (a, b = +-1), tau in the 12 Hurwitz lines"""
    gi = conj(g); pw = {1: g, -1: gi, 2: mul(g, g), -2: mul(gi, gi)}
    out = set()
    for a in (1, -1, 2, -2):
        for t1 in HUR:
            x = mul(t1, pw[a])
            for t2 in HUR: out.add(ray(mul(x, t2)))
    for a in (1, -1):
        for b in (1, -1):
            for t1 in HUR:
                x = mul(t1, pw[a])
                for t2 in HUR:
                    y = mul(mul(x, t2), pw[b])
                    for t3 in HUR: out.add(ray(mul(y, t3)))
    return out

def glist(D1):
    R, hur = rational_rays(min(D1, 7))
    reps = reps_of(R)
    # rotations about a coordinate axis, larger denominators (the type of the known construction)
    for a in [(12, 5, 0, 0), (15, 8, 0, 0), (24, 7, 0, 0), (21, 20, 0, 0)]:        # denominators 13, 17, 25, 29
        if D1 >= 8: reps.append(ray(a))
    return reps

if __name__ == '__main__':
    fam = sys.argv[1]; ok = True; t0 = time.time()
    # controls: the known four labels have a law, and the scan would see it (it is {g, g h} plus {g^-1, g^-1 h})
    g = (4, 3, 0, 0); h = (1, 1, 1, 1)
    four = [ray(g), ray(mul(g, h)), ray(conj(g)), ray(mul(conj(g), h))]
    f4 = law(addresses(OLD + four))[0]; print('control: known four labels have a law:', f4); ok &= f4
    pair = law(addresses(OLD + four[:2])); print('control: the pair {g, g h} alone: law', pair[0], '| lines', pair[1], '| rank', pair[2]); ok &= (not pair[0])
    e = (0, 1, 1, 0); g0 = mul(e, OLD[0]); h0 = mul(mul(e, g0), conj(e))
    f3 = law3(ray(g0), ray(h0), (3, 4, 0, 0))[0]; print('control: octahedral pair plus a third label has a law:', f3); ok &= f3
    if fam == 'F0':
        D0 = int(sys.argv[2]); R, hur = rational_rays(D0); reps = reps_of(R)
        print('F0: rays', len(R), '| orbit representatives', len(reps)); found = []; n = 0; hist = {}
        for g in reps:
            for tau in OLD:
                x = ray(mul(g, tau))
                f, nl, rk = law(addresses(OLD + [g, x])); n += 1; hist[(nl, rk)] = hist.get((nl, rk), 0) + 1
                if f: found.append((g, x)); print('LAW FOUND:', g, x, nl, rk, flush=True)
        print('F0 pairs tested:', n, '| with a law:', len(found), '| (lines, rank) histogram:', sorted(hist.items()))
    else:
        D1 = int(sys.argv[2]); D2 = int(sys.argv[3]); G = glist(D1)
        R2, hur = rational_rays(D2); hurset = set(hur)
        lo = int(sys.argv[4]) if len(sys.argv) > 5 else 0; hi = int(sys.argv[5]) if len(sys.argv) > 5 else len(G)
        print(fam, ': representatives g', len(G), '| rays t of denominator <=', D2, ':', len(R2), '| doing g index', lo, 'to', hi)
        found = []; n = 0; minlines = 99
        for gi_ in range(lo, hi):
            g = G[gi_]; W = (words(g) | set(R2)) - hurset
            seconds = [ray(mul(g, tau)) for tau in OLD] if fam == 'F1' else [ray(conj(g))]
            for x in seconds:
                if x == g or x in hurset: continue
                for t in sorted(W):
                    if t == g or t == x: continue
                    f, nl, rk = law3(g, x, t); n += 1
                    if nl < minlines: minlines = nl
                    if f: found.append((g, x, t, nl, rk)); print('LAW FOUND:', g, x, t, '| lines', nl, '| rank', rk, flush=True)
            print('g', gi_, g, 'done | third labels', len(W), '| tested so far', n, '| laws so far', len(found), '| %.0f s' % (time.time() - t0), flush=True)
        print(fam, 'triples tested:', n, '| with a law:', len(found), '| fewest address lines met:', minlines)
    print('RESULT:', 'controls as expected' if ok else 'CONTROL FAILED', '| no law' if not found else '| %d laws' % len(found))
    sys.exit(0 if ok else 1)
