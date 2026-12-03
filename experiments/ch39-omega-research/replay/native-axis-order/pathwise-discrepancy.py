"""Exact circular discrepancy extrema of same-trajectory clock agreement."""
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path


native = run_path(str(Path(__file__).with_name("time-decimation.py")))
pairs, word, grouped = native["PAIRS"], native["word"], native["grouped"]
labels = tuple(permutations((1,2,3)))


def alignment(axes):
    coarse = grouped(axes)
    return next((p for p in labels if
                 all(p[a-1] == b for a,b in zip(coarse,axes[:len(coarse)],strict=True))), None)


def witness(pair, length, gate):
    """Build a compatible word with its first return at the chosen odd gate."""
    a,b = pair
    c = a^b
    calibration = {a:c,b:b,c:a}
    axes = list(word(pair,(0,)*(gate-3)))
    # Reverse the reference pair at the desired return. The missing axis is preserved.
    axes.extend((axes[-2], axes[-2]^axes[-1]))
    while len(axes) < 2*length:
        read = axes[len(axes)//2]
        missing = calibration[read]
        possible = [v for v in (1,2,3) if v != missing and v != axes[-1]]
        first = possible[0]
        axes.extend((first,first^missing))
    assert len(axes) == 2*length and alignment(axes) is not None
    decisions = tuple(int(axes[t] == axes[t-2]) for t in range(2,len(axes)))
    assert decisions.index(1)+3 == gate
    assert decisions[gate-2:gate+1] == (0,0,1)
    return decisions


def circular_runs(segments):
    runs = []
    for accepted,width in segments:
        if runs and runs[-1][0] == accepted:
            runs[-1] = (accepted,runs[-1][1]+width)
        else:
            runs.append((accepted,width))
    if len(runs)>1 and runs[0][0]==runs[-1][0]:
        runs[0]=(runs[0][0],runs[0][1]+runs.pop()[1])
    return runs


def extrema(runs, total, budget):
    assert sum(width for _,width in runs)==total
    mass = sum(width for accepted,width in runs if accepted)
    if len(runs)==1:
        return (Fraction(mass,total),)*3
    cap = total*budget
    lo=mass-sum(min(cap,w) for flag,w in runs if flag)
    hi=mass+sum(min(cap,w) for flag,w in runs if not flag)
    return Fraction(lo,total), Fraction(mass,total), Fraction(hi,total)


def exact(length, denominator, fixed):
    n=2*length-2
    segments=[]
    for pair in pairs:
        for t in range(5,2*length-2,2):
            witness(pair,length,t)
        for digits in product((0,1), repeat=n):
            # The return is the left child. Digits here are in spatial order.
            returns=tuple(1-d for d in digits)
            pi=alignment(word(pair,returns))
            if pi is not None and 1 in returns:
                t=returns.index(1)+3
                if 5<=t<=2*length-2:
                    assert t%2==1 and returns[t-2:t+1]==(0,0,1)
            segments.append((pi is not None if fixed is None else pi==fixed,
                             (denominator-1)**sum(digits)))
    return circular_runs(segments), 6*denominator**n


if __name__ == "__main__":
    for m in range(4,8):
        for denominator in (3,4,9):
            for fixed in (None,(3,2,1),(1,2,3),(2,3,1)):
                runs,total = exact(m,denominator,fixed)
                last=Fraction(-1)
                for d in (0,Fraction(1,24),Fraction(1,6),1):
                    lo,h,hi=extrema(runs,total,d)
                    assert 0<=lo<=h<=hi<=1 and last<=hi
                    if not d: assert lo==hi
                    last=hi
                    if m==6 and denominator==4 and d==Fraction(1,24):
                        print("preassigned",fixed,"min,Haar,max:",lo,h,hi)
