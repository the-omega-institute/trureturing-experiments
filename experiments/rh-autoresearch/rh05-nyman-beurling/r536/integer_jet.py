"""Integer-residue exponential jets for the existing finite-period recurrence.

The perturbation differentiates the integer residue, and the final readout
divides by the original denominator. No source terms or cusps are discarded.
"""

from fractions import Fraction as F
from pathlib import Path
import importlib.util
import json
from math import gcd
import sys
import time

from flint import arb, arb_series, ctx

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('finite_base',HERE.parent/'r534/scaled_paired_tail.py')
base=importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)


class IntegerJet(base.FiniteBernoulli):
    def __init__(self,length,start,phase):
        super().__init__(length,start,phase)
        self.modulus=self.phase.denominator
        def coefficients(c,e):
            raw=e*self.modulus
            assert raw.denominator==1
            raw=raw.numerator
            return c,raw,raw*raw
        self.integer_rows=[]
        for n,top,cu,eu,cv,ev,fc,fe in self.levels:
            self.integer_rows.append((
                coefficients(n*cu+top*cv,n*eu+top*ev),
                coefficients(cv,ev),coefficients(fc,fe),coefficients(cu,eu)))
        self.offset=coefficients(0,self.phase_offset)

    def evaluate(self,t):
        exponentials={0:(arb(1),arb(0))}
        bound_bits=2*ctx.prec+4*self.modulus.bit_length()+256
        tiny=arb(0,arb(2)**(-bound_bits))
        self.bounded_exp_count=0
        def jet(data,minus_one=False):
            c,e,e2=data
            if c not in exponentials:
                v=-t*c
                if v < -bound_bits:
                    # exp(v)<exp(-B)<2^-B for B>0. This is an
                    # enclosure of the exponential, not a source cutoff.
                    scalar=tiny
                    em1=scalar-1
                    self.bounded_exp_count+=1
                elif v < arb(-1)/2:
                    scalar=v.exp()
                    em1=scalar-1
                else:
                    em1=v.expm1()
                    scalar=em1+1
                exponentials[c]=(scalar,em1)
            scalar,em1=exponentials[c]
            return arb_series([em1 if minus_one else scalar,scalar*e,scalar*e2/2],3)
        child=None
        for terminal,vertical,factor,horizontal in reversed(self.integer_rows):
            numerator=-jet(terminal,True)
            if child is not None:
                numerator+=jet(vertical,True)*child
            child=jet(factor)*numerator/(-jet(horizontal,True))
        actual=jet(self.offset)*child
        return (2*actual[2]/self.modulus-actual[1])/self.modulus+actual[0]/6


def tests():
    ctx.prec=1024
    count=0
    for start in [1,7,10**20+3]:
        for length in [1,2,9,29]:
            for q in range(1,12):
                for a in range(q):
                    if gcd(a,q)!=1:
                        continue
                    phase=F(a,q)
                    ev=IntegerJet(length,start,phase)
                    for t in [base.ball(F(1,16)),arb(2).log()]:
                        val=ev.evaluate(t)
                        direct=sum((base.ball(base.b((start+j)*phase))*(-j*t).exp()
                                    for j in range(length)),arb(0))
                        assert val.overlaps(direct)
                        assert val.rad()<arb(2)**-850
                        count+=1
    bounded_checks=0
    for phase in [F(0),F(1,3),F(2,5)]:
        for t in [arb(5000),arb(10000)]:
            ev=IntegerJet(29,7,phase)
            val=ev.evaluate(t)
            direct=sum((base.ball(base.b((7+j)*phase))*(-j*t).exp()
                        for j in range(29)),arb(0))
            assert ev.bounded_exp_count>0 and val.overlaps(direct)
            assert val.rad()<arb(2)**-850
            bounded_checks+=1
    result={'direct_finite_source_checks':count,
            'bounded_exponential_fixture_checks':bounded_checks,
            'supporting_assertions':count+bounded_checks,'precision_bits':ctx.prec,
            'scope':'independent finite-source comparisons of optimized integer jet'}
    (HERE/'integer_jet.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))


if __name__=='__main__':
    tests()
