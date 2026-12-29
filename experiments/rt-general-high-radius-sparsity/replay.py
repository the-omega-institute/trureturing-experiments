from fractions import Fraction as F
assert 256*15**5<400*14**5
assert 1-F(1,16)-F(1,10240)>F(9,10)
assert F(9,10)>F(1,16)
assert 4*16*20==1280
print("PASS exact radius cap, separation margin and packing constants")
