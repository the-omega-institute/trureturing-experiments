"""Sharp upper bound for a single observed Chair44 label at any reference site."""
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

source = Path(__file__).with_name("chair-label-paths.py")
if not source.exists():
    source = Path(__file__).parent.parent / "chair-label-paths" / source.name
chair = run_path(str(source))
TARGET = Fraction(27,128)
SIZE = 168

def variation_at(tables, offset):
    second = tuple(a+b for a,b in zip(offset,(1,1,-1)))
    return sum(abs(chair["mass"](tables,offset,i)[0] - chair["mass"](tables,second,i)[0]) for i in range(SIZE))

def check(tables):
    identity = tuple(range(SIZE))
    initial = (1, (1,1,-1), identity, identity, (0,)*SIZE, SIZE*TARGET)
    seen = {initial}
    queue = deque([initial])
    cases = Counter()
    while queue:
        sign, carry, floor_map, pole_map, readings, deficit = queue.popleft()
        for digit, transition in tables.items():
            added = tuple(x+y for x,y in zip(digit,carry))
            next_carry = tuple(x//2 for x in added)
            second_digit = tuple(x%2 for x in added)
            floor = tuple(floor_map[i] for i in transition)
            pole = tuple(pole_map[i] for i in tables[second_digit])
            difference = Counter(floor)
            difference.subtract(pole)
            new = tuple(8*x + sign*difference[i] for i,x in enumerate(readings))
            gain = sum(abs(x)-8*abs(y) for x,y in zip(new,readings))
            new_deficit = 8*deficit - gain
            if new_deficit >= Fraction(2*SIZE,9):
                cases["bounded tail"] += 1
                continue
            if len(set(floor)) == len(set(pole)) == 1:
                exact = [9*x for x in new]
                exact[floor[0]] -= sign*SIZE
                exact[pole[0]] += sign*SIZE
                correction = sum(abs(x)-9*abs(y) for x,y in zip(exact,new))
                assert correction <= 9*new_deficit
                cases["constant"] += 1
                continue
            clipped = tuple(max(-24,min(24,x)) for x in new)
            state = (-sign,next_carry,floor,pole,clipped,new_deficit)
            if state in seen:
                cases["seen"] += 1
            else:
                seen.add(state)
                queue.append(state)
                cases["new"] += 1
    assert len(seen) == 14
    assert cases == {"bounded tail":69,"constant":24,"seen":6,"new":13}
    return len(seen),cases

if __name__ == "__main__":
    tables = chair["transitions"](Path(sys.argv[1]))
    print("abstract states and transitions",check(tables))
    for offset in [(1,1,-2),(-3,-3,2)]:
        assert variation_at(tables,offset)==TARGET
        print("attaining floor offset",offset,"total variation",TARGET)
