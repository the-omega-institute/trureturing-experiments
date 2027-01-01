from replay import Q, X, q, G, B, trap
# Uniform multiplicative intervals, using the base (unmixed) q, independent of density test.
for a,b,expected in [(Q(5,2),Q(25,2),Q(133,89280)),(Q(2),Q(12),Q(9953,446400)),(Q(2),Q(14),Q(20321,535680))]:
    knots=sorted({a,b}|{x for x in X if a<x<b})
    capwin=max(q(x) for x in knots)
    margin=trap(q,knots)+B-G
    assert margin>0 and capwin==Q(31,54)
    assert margin/(capwin*(b-a))==expected
print('uniform interval certificates PASS')
