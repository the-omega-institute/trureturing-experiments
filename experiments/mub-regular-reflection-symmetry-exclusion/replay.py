from fractions import Fraction as F
import itertools
assert 4*F(1,3)**2 != F(1,3)
perms=[]
for p in itertools.permutations(range(3)):
 if all(p[p[i]]==i for i in range(3)):
  fixed=sum(p[i]==i for i in range(3))
  assert fixed in [1,3]
  perms.append(fixed)
assert sorted(perms)==[1,1,1,3]
print('PASS: exact rank-one reflection flatness contradiction, complete permutation-of-three involution cases')
