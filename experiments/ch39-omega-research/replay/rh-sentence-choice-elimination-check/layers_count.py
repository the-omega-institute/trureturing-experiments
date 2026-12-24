#!/usr/bin/env python3
"""Count the layers used by Theorem A (the first draft of rh-sentence-choice-elimination.md said a constant c exists but did not compute it).

An integer q stands for layer omega+n+q.  Rules: a set of objects of layer q is in layer q+1; the Kuratowski pair of two
objects of layer q is in layer q+2; a lower object is first raised to the layer of the higher one by singletons;
a finite sequence of layer-q objects is a set of pairs <i,s_i>, layer q+3.
The coding follows sections 2.1, 2.2, 3.1 of the proof; where the proof leaves the coding open (structures S_z as one
object, recursion function, satisfaction relation) one explicit choice is fixed here.  Another choice changes c.
"""


def SET(q):
    return q + 1


def PAIR(*qs):
    return max(qs) + 2


def SEQ(q):
    return SET(PAIR(q))


rows = []


def rec(name, q, how):
    rows.append((name, q, how))
    return q


obj = rec('code of an object of layer <= omega+n', PAIR(0), 'pair of a tag and a layer omega+n object')
letter = rec('letter of a word', max(obj, PAIR(0)), 'object code, or pair of tag n+2 and a number')
word = rec('word', SEQ(letter), 'finite sequence of letters')
v = rec('[v], a set of words: layer nu_0', SET(word), 'nu_0 = omega+n+6 in the text')
wo = rec('well-order R on layer nu_0', SET(PAIR(v)), 'set of pairs')
idx = rec('|R|, element of Y', SET(wo), 'isomorphism class')
Y = rec('Y = O_{nu_0}', SET(idx), 'set of classes')
tri = rec('order of Y as an object', SET(PAIR(idx)), 'set of pairs')
d = rec('code of an element of D (index or object)', PAIR(idx, obj), 'tag + index, tag + raised object code')
D = rec('D_z, H', SET(d), 'sets of codes')
j = rec('injection j : H -> nu_0', SET(PAIR(d, v)), 'set of pairs')
rel = rec('tuple in a relation of S_z (arity <= 3)', SEQ(d), 'sequence of length <= 3')
S = rec('S_z as one object', SET(PAIR(rel)), 'set of pairs <relation number, tuple>')
f = rec('attempt / recursion function z -> S_z', SET(PAIR(idx, S)), 'set of pairs, (W2)')
sat = rec('satisfaction relation of S_z', SET(PAIR(SEQ(d))), 'set of pairs <formula, assignment>')
run = rec('run of the stack machine', SEQ(SEQ(d)), 'sequence of stacks')
pi = rec('collapse pi on layers <= k, as a set', SET(PAIR(d)), 'set of pairs of codes')
pirec = rec('recursion on k for pi', SET(PAIR(pi)), 'function from N, lemma 2.1')
assert v == 6 and idx == 10 and d == 12            # the three values stated in the text
for r in rows:
    print('omega+n+%-3d %-45s %s' % (r[1], r[0], r[2]))
c = max(r[1] for r in rows)
print('highest layer: omega+n+%d, so c = %d with this coding; comprehension (T5_1) is used for layer numbers <= n+%d' % (c, c, c - 1))
print('Hartogs step for layer nu: O_nu is in layer nu+%d, its order in layer nu+%d' % (Y - v, tri - v))
