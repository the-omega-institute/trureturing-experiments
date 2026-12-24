#!/usr/bin/env python3
"""Lemma 2.3 of rh-sentence-choice-elimination.md (numbering a closure by sets of words) on random finite examples.

D finite, P subset of D, F(e, d_1..d_m) random (arities 0..3).  All words up to length L are executed on the empty stack.
Checked: (1) facts 1-3 on the execution relation; (2) every value of a word lies in the closure H of P under F, and every
element of H reached with few steps has a word; (3) the sets [v] are non-empty and pairwise disjoint on that part.
"""
import itertools
import random


def run(word, stack, F):
    s = tuple(stack)
    for a in word:
        if a[0] == 'x':
            s = s + (a[1],)
        else:
            _, e, m = a
            if len(s) < m:
                return None
            s = s[:len(s) - m] + (F[(e, s[len(s) - m:])],)
    return s


def main():
    rng = random.Random(3)
    ex = conc = fr = 0
    for _ in range(60):
        n = rng.randint(3, 6)
        D = range(n)
        P = rng.sample(list(D), rng.randint(1, 2))
        ops = [(0, 1), (1, 2)] + ([(2, 0)] if rng.random() < 0.3 else []) + ([(3, 3)] if rng.random() < 0.3 else [])
        F = {(e, t): rng.randrange(n) for e, m in ops for t in itertools.product(D, repeat=m)}
        letters = [('x', p) for p in P] + [('f', e, m) for e, m in ops]
        L = 6 if len(letters) <= 4 else 5
        val = {}
        words = []
        for k in range(L + 1):
            for w in itertools.product(letters, repeat=k):
                s = run(w, (), F)
                if s is not None:
                    words.append((w, s))
                    if len(s) == 1:
                        val.setdefault(s[0], set()).add(w)
        ex += len(words)
        # closure by terms, with the least word length of a term for each element
        size = {p: 1 for p in P}
        changed = True
        while changed:
            changed = False
            for e, m in ops:
                for t in itertools.product(list(size), repeat=m):
                    v, c = F[(e, t)], 1 + sum(size[x] for x in t)
                    if c < size.get(v, 10 ** 9):
                        size[v] = c
                        changed = True
        assert set(val) == {v for v, c in size.items() if c <= L}
        assert all(not (val[a] & val[b]) for a, b in itertools.combinations(val, 2))
        for _ in range(300):
            (w, s), (w2, s2) = rng.choice(words), rng.choice(words)
            assert run(w + w2, (), F) == s + s2                      # facts 2 and 3
            conc += 1
            t = tuple(rng.randrange(n) for _ in range(rng.randint(0, 3)))
            assert run(w, t, F) == t + s                             # fact 2
            fr += 1
    print('60 random (D,P,F): %d executable words, values = elements of the closure with a word of that length,' % ex)
    print('  sets [v] disjoint; %d concatenations and %d stack extensions correct' % (conc, fr))


if __name__ == '__main__':
    main()
